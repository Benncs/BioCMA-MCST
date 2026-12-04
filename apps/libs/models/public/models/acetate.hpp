#ifndef __ACETATE_MODEL_HPP__
#define __ACETATE_MODEL_HPP__

#include "Kokkos_Assert.hpp"
#include "Kokkos_Core_fwd.hpp"
#include "Kokkos_Macros.hpp"
#include "Kokkos_MathematicalFunctions.hpp"
#include "common/common.hpp"
#include "common/env_var.hpp"
#include "common/static_for.hpp"
#include "common/traits.hpp"
#include "mc/macros.hpp"
#include "models/utils.hpp"
#include <array>
#include <mc/prng/prng_extension.hpp>
#include <mc/traits.hpp>
#include <numbers>
#include <optional>
#include <string_view>

namespace Models
{

  /**
   * @brief Compile time elemental closure of the reactions of Models::Acetate.
   *
   * Only the growth yields are free parameters; the oxygen and acetate
   * coefficients are the *only* ones that balance carbon and electrons, so
   * they are derived here instead of being tabulated. Everything is per
   * C-mole of the carbon substrate, with NH3 as nitrogen source; water closes
   * H and O automatically once C, N and the electrons balance.
   *
   * Nothing in this namespace is evaluated at run time.
   */
  namespace Stoichiometry
  {
    inline constexpr double m_o2 = 32.0;           ///< [g/mol]
    inline constexpr double m_cmol_glucose = 30.0; ///< C6H12O6, 180/6 [g/Cmol]
    inline constexpr double m_cmol_acetate = 30.0; ///< C2H4O2, 60/2   [g/Cmol]
    inline constexpr double m_cmol_biomass = 24.6; ///< CH1.8O0.5N0.2  [g/Cmol]
    inline constexpr double m_co2 = 44.0;          ///< [g/mol]

    /// Degree of reduction per C-mole
    inline constexpr double gamma_glucose = 4.0; ///< 4 + 2 - 2
    inline constexpr double gamma_acetate = 4.0; ///< (2*4 + 4 - 2*2)/2
    inline constexpr double gamma_biomass = 4.2; ///< 4 + 1.8 - 1.0 - 0.6

    /// Electrons left by 1 g of substrate once y_x g of biomass are built.
    /// They must go somewhere: to O2 if the reaction is oxidative, to acetate
    /// if it is fermentative. This is what forbids an arbitrary acetate yield.
    constexpr double
    e_surplus(double m_cmol_sub, double gamma_sub, double y_x)
    {
      return gamma_sub / m_cmol_sub - gamma_biomass * y_x / m_cmol_biomass;
    }

    /// Carbon balance: gCO2 per g of substrate
    constexpr double
    y_co2(double m_cmol_sub, double y_x, double y_ac = 0.0)
    {
      return m_co2
             * (1.0 / m_cmol_sub - y_x / m_cmol_biomass
                - y_ac / m_cmol_acetate);
    }

    /// sub + O2 -> X + CO2 (+H2O) : gO2 per g of substrate.
    /// At y_x = 0 this gives back the complete combustion demand, 192/180 for
    /// glucose: that value is only correct for a reaction that does not grow.
    constexpr double
    y_o2_ox(double m_cmol_sub, double gamma_sub, double y_x)
    {
      return m_o2 * e_surplus(m_cmol_sub, gamma_sub, y_x) / 4.0;
    }

    /// sub -> X + Ac + CO2 (+H2O) : gAc per g of substrate
    constexpr double
    y_ac_fer(double m_cmol_sub, double gamma_sub, double y_x)
    {
      return m_cmol_acetate * e_surplus(m_cmol_sub, gamma_sub, y_x)
             / gamma_acetate;
    }
  } // namespace Stoichiometry

  /**
   * @brief Acetate model with explicit oxygen limitation.
   *
   * Derived from Models::SimpleAcetate, this model adds dissolved oxygen as a
   * third liquid species.
   *
   * @warning The transfer kernel hardcodes the oxygen row of the kla matrix to
   * index 1, so the species ordering (S, O2, Ac) must not be changed.
   *
   * Four lumped reactions, by decreasing priority:
   *
   *  - @c i_go  S + O2 -> X + CO2      respiration
   *  - @c i_ao  Ac + O2 -> X + CO2     acetate re-uptake
   *  - @c i_ov  S -> Ac                overflow, no growth
   *  - @c i_fe  S -> X + Ac + CO2      fermentation
   *
   *
   * As in SimpleAcetate the internal unit is the elongation rate
   * a [m/s], converted to a mass flux through the linear density.
   */
  struct Acetate
  {
    using uniform_weight = std::true_type;
    using Self = Acetate;
    using FloatType = float;
    /// Initial growth capacity a_p, as a fraction of a_max_m (mean of the
    /// initial log-normal draw). Read on the host by get_config() and passed
    /// by value to init(), so it reaches the device.
    using Config = FloatType;

    enum class particle_var : int // NOLINT
    {
      length = 0,
      l_max,
      a_p,
      a_max,
      // Export
      a_e,
      a_go,
      a_fe,
      a_ao,
      // Contributions
      phi_s,
      phi_o2,
      phi_a,
      __COUNT__
    };

    static constexpr std::size_t n_var
        = INDEX_FROM_ENUM(particle_var::__COUNT__);

    static constexpr std::string_view name = "acetate";
    using SelfParticle = MC::ParticlesModel<Self::n_var, Self::FloatType>;

    /// Liquid species: glucose, dioxygen, acetate, Co2
    static constexpr std::size_t n_c = 4;

    using SelfContribs = MC::ParticlesContribs<Self::n_c, Self::FloatType>;

    /**
     *
     * Use enumeration, not MODEL_CONSTANT: they are used as runtime
     * subscripts of Kokkos::Array in the device kernels and nvcc rejects a
     * `static constexpr` scalar there ("undefined in device code"). An
     * enumerator has no storage, so it is always usable on the device.
     */
    /// Species indices, O2 has to stay at index 1 (gas/liquid transfer)
    enum species_index : std::size_t
    {
      S = 0,
      O2 = 1,
      Ac = 2,
      Co2 = 3,
      N_N = n_c
    };

    /// Reaction indices
    enum reaction_index : std::size_t
    {
      i_go = 0, // glucose oxidation
      i_fe = 1, // glucose fermentation
      i_ov = 2, // acetate overflow
      i_ao = 3, // acetate oxidation
      N_R = 4
    };

    using reaction_rates = Kokkos::Array<FloatType, N_R>;
    using uptake_rates = Kokkos::Array<FloatType, N_N>;

    MODEL_CONSTANT FloatType l_max_m = 4.69e-6;      // 2e-6;         // m
    MODEL_CONSTANT FloatType l_min_m = l_max_m / 2.; // m
    MODEL_CONSTANT FloatType d_m = 0.6e-6;           // m
    MODEL_CONSTANT FloatType lin_density
        = c_linear_density(static_cast<FloatType>(1000), d_m); // kg/m

    /// Monod affinity constants [kg/m^3]
    // Fluxes of one cell are ~1e-19 kg/s: computed in pg (1e-15 kg) so that
    // products with small concentrations stay normal floats
    MODEL_CONSTANT FloatType mass_scale = 1e15F;                        // pg/kg
    MODEL_CONSTANT FloatType lin_density_pg = lin_density * mass_scale; // pg/m
    MODEL_CONSTANT FloatType k_s = 1e-3;
    /// Anane et. al 2017 (Biochem. Eng. J).
    MODEL_CONSTANT FloatType k_o = 1e-5;
    MODEL_CONSTANT FloatType k_a = 1e-4;

    // Stoichiometry, growth yields

    MODEL_CONSTANT FloatType y_x_go = 0.5F;  ///< gX/gS
    MODEL_CONSTANT FloatType y_x_fe = 0.15F; ///< gX/gS
    MODEL_CONSTANT FloatType y_x_ov = 0.0F;  ///< overflow does not grow
    MODEL_CONSTANT FloatType y_x_ao = 0.33F; ///< gX/gAc

    /// gO2/gS, 0.384
    MODEL_CONSTANT FloatType y_o2_go = static_cast<FloatType>(
        Stoichiometry::y_o2_ox(Stoichiometry::m_cmol_glucose,
                               Stoichiometry::gamma_glucose,
                               y_x_go));
    /// gO2/gAc
    MODEL_CONSTANT FloatType y_o2_ao = static_cast<FloatType>(
        Stoichiometry::y_o2_ox(Stoichiometry::m_cmol_acetate,
                               Stoichiometry::gamma_acetate,
                               y_x_ao));

    /// gAc/gS produced by fermentation, 0.808
    MODEL_CONSTANT FloatType y_ac_fe = static_cast<FloatType>(
        Stoichiometry::y_ac_fer(Stoichiometry::m_cmol_glucose,
                                Stoichiometry::gamma_glucose,
                                y_x_fe));
    /// gAc/gS produced by overflow. C6H12O6 -> 3 C2H4O2 balances as is, so 1
    MODEL_CONSTANT FloatType y_ac_ov = static_cast<FloatType>(
        Stoichiometry::y_ac_fer(Stoichiometry::m_cmol_glucose,
                                Stoichiometry::gamma_glucose,
                                y_x_ov));

    /// gCO2/gS
    MODEL_CONSTANT FloatType y_co2_go = static_cast<FloatType>(
        Stoichiometry::y_co2(Stoichiometry::m_cmol_glucose, y_x_go, 0));

    /// gCO2/gAc
    MODEL_CONSTANT FloatType y_co2_ao = static_cast<FloatType>(
        Stoichiometry::y_co2(Stoichiometry::m_cmol_acetate, y_x_ao, 0));

    /// gCO2/gS
    MODEL_CONSTANT FloatType y_co2_fe = static_cast<FloatType>(
        Stoichiometry::y_co2(Stoichiometry::m_cmol_glucose, y_x_fe, y_ac_fe));

    /// gCO2/gS (no growth: y_x = 0)
    MODEL_CONSTANT FloatType y_co2_ov = static_cast<FloatType>(
        Stoichiometry::y_co2(Stoichiometry::m_cmol_glucose, 0, y_ac_ov));

    /// Inverse yields: metabolism_v2 multiplies instead of dividing
    MODEL_CONSTANT FloatType inv_y_x_go = static_cast<FloatType>(1) / y_x_go;
    MODEL_CONSTANT FloatType inv_y_x_fe = static_cast<FloatType>(1) / y_x_fe;
    MODEL_CONSTANT FloatType inv_y_x_ao = static_cast<FloatType>(1) / y_x_ao;
    MODEL_CONSTANT FloatType inv_y_o2_go = static_cast<FloatType>(1) / y_o2_go;
    MODEL_CONSTANT FloatType inv_y_o2_ao = static_cast<FloatType>(1) / y_o2_ao;

    /// Rows of the stoichiometric matrix: the liquid species, then biomass
    enum stoichiometry_row : std::size_t
    {
      X = N_N,
      N_ROWS = N_N + 1
    };

    using species_rates = Kokkos::Array<FloatType, N_ROWS>;
    using stoichiometry_matrix
        = Kokkos::Array<Kokkos::Array<FloatType, N_R>, N_ROWS>;

    /// Stoichiometric matrix [g/g of substrate], species x reactions.
    /// Columns follow reaction_index, rows follow species_index then X.
    /// Negative = consumed, positive = produced.
    MODEL_CONSTANT stoichiometry_matrix stoichiometry = { {
        //   go         fe        ov        ao
        { { -1, -1, -1, 0 } },                          // S
        { { -y_o2_go, 0, 0, -y_o2_ao } },               // O2
        { { 0, y_ac_fe, y_ac_ov, -1 } },                // Ac
        { { y_co2_go, y_co2_fe, y_co2_ov, y_co2_ao } }, // Co2
        { { y_x_go, y_x_fe, y_x_ov, y_x_ao } },         // X
    } };

    // A reaction cannot need a negative amount of O2 or acetate, nor build
    // more carbon than its substrate carries.
    static_assert(y_o2_go > 0.F
                      && y_x_go <= Stoichiometry::m_cmol_biomass
                                       / Stoichiometry::m_cmol_glucose,
                  "i_go: y_x too high, negative O2 or CO2");
    static_assert(y_o2_ao > 0.F
                      && y_x_ao <= Stoichiometry::m_cmol_biomass
                                       / Stoichiometry::m_cmol_acetate,
                  "i_ao: y_x too high, negative O2 or CO2");
    static_assert(y_ac_fe > 0.F && y_ac_fe < y_ac_ov,
                  "i_fe: y_x too high, cannot grow and excrete as much acetate "
                  "as the pure overflow");

    /// Oxygen uptake capacity, as a multiple of the stoichiometric demand of a
    /// fully respired glucose uptake. Above 1 the cell is never limited by its
    /// own uptake machinery, only by the dissolved oxygen available.
    /// @note the fermentation onset does not depend on @c y_o2_go: the
    /// respirable glucose is min(phi_S, f_o2_max * phi_s_max * monod(O2)), the
    /// yield cancels between the capacity and the phi[O2]/y_o2_go bound.
    MODEL_CONSTANT FloatType f_o2_max = 1.2;
    /// Acetate uptake capacity relative to the glucose one
    MODEL_CONSTANT FloatType f_ac_max = 1. / 3.;

    MODEL_CONSTANT FloatType a_max_m = l_max_m / 3600.;
    MODEL_CONSTANT FloatType alpha_pa = 0.45;
    MODEL_CONSTANT FloatType phi_s_max
        = lin_density * a_max_m
          / (y_x_go
             + alpha_pa * y_x_ao); // a_max_m * lin_density / y_x_go; // kg/s

    MODEL_CONSTANT FloatType phi_a_max = phi_s_max * alpha_pa;      // kg/s
    MODEL_CONSTANT FloatType phi_s_max_pg = phi_s_max * mass_scale; // pg/s
    MODEL_CONSTANT FloatType phi_a_max_pg = phi_a_max * mass_scale; // pg/s

    // constexpr FloatType mu_exp
    //     = a_max_m * std::numbers::ln2 / (l_max_m / 2) * 3600;

    /// Highest biomass concentration the reactor is expected to reach
    /// [kg/m^3]. Sizes the cap below, no influence on the metabolism;
    /// overestimating it only makes the cap engage a little earlier.
    MODEL_CONSTANT FloatType x_c_max = 30.;
    /// One explicit step removes at most 1/f_pos of the local concentration
    MODEL_CONSTANT FloatType f_pos = 2.;
    /// Only there so that d_t = 0 does not divide by zero
    MODEL_CONSTANT FloatType d_t_floor = 1e-30;

    /// Lowest admissible growth capacity [m/s]. a_p has to stay *strictly*
    /// positive: it is the only thing that lets a starved lineage grow again,
    /// and log(a_p) is taken at every division.
    MODEL_CONSTANT FloatType a_p_min = 1e-5F * a_max_m;

    MODEL_CONSTANT FloatType sigma_log_inheritance = 0.2;

    // /// Regression of the newborn capacity toward its own a_max at division.
    // /// a_e <= a_p holds by construction, so a redistribution centred on the
    // /// performance of the mother alone (0) is a one way ratchet: the
    // capacity
    // /// of a lineage can only decrease and collapses to 0 over the
    // generations. MODEL_CONSTANT FloatType a_p_recovery = 0.25F;

    MODEL_CONSTANT auto l_max_dist
        = MC::Distributions::TruncatedNormal<FloatType>(
            l_max_m, 5.15751878329e-7, 0, 1);

    MODEL_CONSTANT auto l_dist = MC::Distributions::TruncatedNormal<FloatType>(
        l_max_m * 0.75, l_max_m / 10., 0.7 * l_min_m, l_max_m * 1.3);

    static FloatType r_inhl;

    /// Host side, see Config. Defined in config_loader.cpp
    static Config get_config(const ExecInfo& info, std::size_t n);

    KOKKOS_INLINE_FUNCTION static void init(const MC::pool_type& random_pool,
                                            std::size_t idx,
                                            const SelfParticle& arr,
                                            const Config& ap_0);

    KOKKOS_INLINE_FUNCTION static MC::Status
    update([[maybe_unused]] const MC::pool_type& random_pool,
           FloatType d_t,
           std::size_t idx,
           const SelfParticle& arr,
           const SelfContribs& arr_contribs,
           std::size_t position_index,
           const MC::LocalConcentration& c);

    KOKKOS_INLINE_FUNCTION static void
    division(const MC::pool_type& random_pool,
             std::size_t idx,
             std::size_t idx2,
             const SelfParticle& arr,
             const SelfParticle& buffer_arr);

    /**
     * @brief Distribute the available uptake fluxes over the four reactions.
     * @param phi   uptake potentials [kg/s] indexed by species
     * @param nu_p  potential growth rate of the cell [kgX/s]
     * @param nu    out: growth rate effectively realised [kgX/s]
     * @return the reaction fluxes [kg of substrate/s]
     */

    KOKKOS_INLINE_FUNCTION static double
    mass(std::size_t idx, const SelfParticle& arr)
    {
      return GET_PROPERTY(Self::particle_var::length) * lin_density;
    }

    static std::array<std::string_view, Self::n_var>
    names()
    {
      return {
        "length", "l_max", "a_p",   "a_max",  "a_e",   "a_go",
        "a_fe",   "a_ao",  "phi_s", "phi_o2", "phi_a",
      };
    }

    static std::array<std::string_view, Self::n_c>
    species()
    {
      return { "glucose", "O2", "acetate", "co2" };
    }

    /**
     * @brief Uptake potentials of one cell [kg/s], indexed by species.
     *
     * Monod on each substrate, scaled by the capacity of the cell (a_max).
     * O2 and acetate are also capped by @c share: the largest uptake one cell
     * may take from its compartment during the step without the explicit
     * liquid update going negative. Glucose is not capped.
     *
     * @param c_s, c_o2, c_ac  local concentrations, clamped >= 0 [kg/m^3]
     * @param a_max            elongation capacity of the cell [m/s]
     * @param length           length of the cell [m]
     * @param d_t              time step [s]
     */
    KOKKOS_INLINE_FUNCTION static uptake_rates uptake(FloatType c_s,
                                                      FloatType c_o2,
                                                      FloatType c_ac,
                                                      FloatType a_max,
                                                      FloatType length,
                                                      FloatType d_t);

    /**
     * @brief  metabolism().
     *
     * go = min(phi_S, phi_O2/y_o2_go, nu_p/y_x_go); whichever term is the
     * smallest leaves exactly one secondary reaction active:
     * glucose limited -> ao, oxygen limited -> fe, growth limited -> ov.
     * Every secondary reaction is therefore written against go only and the
     * inactive ones vanish by themselves.
     */
    KOKKOS_INLINE_FUNCTION static reaction_rates
    metabolism(const uptake_rates& phi, const FloatType nu_p);
  };

  KOKKOS_INLINE_FUNCTION Acetate::uptake_rates
  Acetate::uptake(const FloatType c_s,
                  const FloatType c_o2,
                  const FloatType c_ac,
                  const FloatType a_max,
                  const FloatType length,
                  const FloatType d_t)
  {
    // const FloatType phi_s_max_p = a_max * lin_density * inv_y_x_go;
    const FloatType phi_o2_max_p = f_o2_max * y_o2_go * phi_s_max_pg;
    // const FloatType phi_ac_max_p = f_ac_max * phi_s_max_p;

    const FloatType share
        = (length * lin_density_pg) / ((f_pos * x_c_max * d_t) + d_t_floor);

    // Monod factors, one division for the three
    const auto [m_s, m_o2, m_ac] = monod_batch(c_s, k_s, c_o2, k_o, c_ac, k_a);

    uptake_rates phi{};
    phi[S] = phi_s_max_pg * m_s;
    phi[O2] = Kokkos::min(phi_o2_max_p * m_o2, share * c_o2);
    phi[Ac] = Kokkos::min(phi_a_max_pg * m_ac, share * c_ac);
    return phi;
  }

  KOKKOS_INLINE_FUNCTION Acetate::reaction_rates
  Acetate::metabolism(const uptake_rates& phi, const FloatType nu_p)
  {
    constexpr auto zero = static_cast<FloatType>(0);
    reaction_rates r = {}; // zero initialised

    const FloatType s_ox = Kokkos::min(phi[S], phi[O2] * inv_y_o2_go);
    const FloatType go = Kokkos::min(s_ox, nu_p * inv_y_x_go);

    const FloatType growth_res = Kokkos::max(nu_p - go * y_x_go, zero);
    const FloatType o2_res = Kokkos::max(phi[O2] - go * y_o2_go, zero);

    r[i_go] = go;

    //>0 iff nu_p limits
    r[i_ov] = s_ox - go;

    //>0 iff o2 limits
    // phi_s limits -> phis=s_0x, phi_s-s_ox=0
    // nu limits -> go = nu <phi_s
    r[i_fe] = Kokkos::min(phi[S] - s_ox, growth_res * inv_y_x_fe);

    //>0 iff gl limits
    const FloatType ox_growth_res
        = Kokkos::min(o2_res * inv_y_o2_ao, growth_res * inv_y_x_ao);

    r[i_ao] = Kokkos::min(phi[Ac], ox_growth_res);

    return r;
  }

  KOKKOS_INLINE_FUNCTION void
  Acetate::init([[maybe_unused]] const MC::pool_type& random_pool,
                std::size_t idx,
                const SelfParticle& arr,
                const Config& ap_0)
  {

    MODEL_CONSTANT auto a_max_dist
        = MC::Distributions::TruncatedNormal<FloatType>(
            a_max_m, a_max_m / 2., 0.5 * a_max_m, a_max_m * 1.5);
    const auto _ap_0 = static_cast<FloatType>(
        Kokkos::log(ap_0 * a_max_m)
        - sigma_log_inheritance * sigma_log_inheritance / 2);

    auto dist_ap
        = MC::Distributions::LogNormal<FloatType>(_ap_0, sigma_log_inheritance);
    static constexpr auto ld = l_dist;
    static constexpr auto lmaxd = l_max_dist;
    //    static constexpr auto lm = l_dist;
    auto gen = random_pool.get_state();
    GET_PROPERTY(particle_var::length) = ld.draw(gen);
    GET_PROPERTY(particle_var::l_max) = lmaxd.draw(gen);
    GET_PROPERTY(particle_var::a_p) = dist_ap.draw(gen);
    GET_PROPERTY(particle_var::a_max) = a_max_dist.mean();
    random_pool.free_state(gen);

    GET_PROPERTY(particle_var::a_e) = 0.;
    GET_PROPERTY(particle_var::a_go) = 0.;
    GET_PROPERTY(particle_var::a_fe) = 0.;
    GET_PROPERTY(particle_var::a_ao) = 0.;
    GET_PROPERTY(particle_var::phi_s) = 0.;
    GET_PROPERTY(particle_var::phi_o2) = 0.;
    GET_PROPERTY(particle_var::phi_a) = 0.;
  }

  KOKKOS_INLINE_FUNCTION MC::Status
  Acetate::update([[maybe_unused]] const MC::pool_type& random_pool,
                  FloatType d_t,
                  std::size_t idx,
                  const SelfParticle& arr,
                  const SelfContribs& arr_contribs,
                  const std::size_t position_index,
                  const MC::LocalConcentration& c)
  {
    const uptake_rates phi
        = uptake(GET_CLAMPED_CONCENTRATION_CAST(FloatType, S),
                 GET_CLAMPED_CONCENTRATION_CAST(FloatType, O2),
                 GET_CLAMPED_CONCENTRATION_CAST(FloatType, Ac),
                 GET_PROPERTY(particle_var::a_max),
                 GET_PROPERTY(particle_var::length),
                 d_t);

    // Growth capacity of the individual, in ]0, a_max] by division()
    const FloatType nu_p = GET_PROPERTY(particle_var::a_p) * lin_density_pg;

    const reaction_rates r = metabolism(phi, nu_p);

    // Liquid contributions [kg/s] and realised growth nu [kgX/s]
    const species_rates d = apply_stoichiometry<stoichiometry>(r);

    constexpr FloatType inv_lin_density
        = static_cast<FloatType>(1) / lin_density_pg;
    const FloatType a_e = d[X] * inv_lin_density;

    GET_PROPERTY(particle_var::a_e) = a_e;
    GET_PROPERTY(particle_var::a_go) = r[i_go] * y_x_go * inv_lin_density;
    GET_PROPERTY(particle_var::a_fe) = r[i_fe] * y_x_fe * inv_lin_density;
    GET_PROPERTY(particle_var::a_ao) = r[i_ao] * y_x_ao * inv_lin_density;

    GET_PROPERTY(particle_var::length) += d_t * a_e;

    // Outputs back in kg/s
    constexpr FloatType inv_mass_scale = static_cast<FloatType>(1) / mass_scale;
    GET_PROPERTY(particle_var::phi_s) = d[S] * inv_mass_scale;
    GET_PROPERTY(particle_var::phi_o2) = d[O2] * inv_mass_scale;
    GET_PROPERTY(particle_var::phi_a) = d[Ac] * inv_mass_scale;

    GET_CONTRIBS(S) = d[S] * inv_mass_scale;
    GET_CONTRIBS(O2) = d[O2] * inv_mass_scale;
    GET_CONTRIBS(Ac) = d[Ac] * inv_mass_scale;
    GET_CONTRIBS(Co2) = d[Co2] * inv_mass_scale;

    return check_div(GET_PROPERTY(Self::particle_var::length),
                     GET_PROPERTY(Self::particle_var::l_max));
  }

  KOKKOS_INLINE_FUNCTION void
  Acetate::division([[maybe_unused]] const MC::pool_type& random_pool,
                    std::size_t idx,
                    std::size_t idx2,
                    const SelfParticle& arr,
                    const SelfParticle& buffer_arr)
  {
    Kokkos::View<FloatType**,
                 ComputeSpace::array_layout,
                 Kokkos::MemoryTraits<Kokkos::MemoryTraitsFlags::Restrict>>
        buffer_e = buffer_arr;

    const FloatType current_l = GET_PROPERTY(particle_var::length);
    const FloatType current_a_e = GET_PROPERTY(particle_var::a_e);
    const FloatType currernt_a_max = GET_PROPERTY(particle_var::a_max);
    // Local copies: nvcc rejects a static constexpr member passed by reference
    // to Kokkos::min/max/clamp ("undefined in device code")
    constexpr FloatType ap_min = a_p_min;
    static constexpr auto local_l = l_max_dist;

    const FloatType new_current_length = current_l / 2.F;
    GET_PROPERTY(particle_var::length) = new_current_length;
    constexpr auto binf = INDEX_FROM_ENUM(particle_var::length);
    constexpr auto bsup = INDEX_FROM_ENUM(particle_var::a_e);
    for (auto i = binf; i < bsup; ++i)
    {
      COPY_PROPERTY_TO(i, idx2, buffer_e);
    }

    // Effective elongation of the mother, floored: a fully starved cell would
    // otherwise give log(0)
    // const FloatType a_e_i = Kokkos::clamp(current_a_e, ap_min, a_max_i);
    // Centre of the redistribution. a_e <= a_p always holds, so centring on
    // a_e alone makes the capacity of a lineage a decreasing sequence that
    // converges to 0; the pull toward a_max keeps a_p away from 0 and lets a
    // starved lineage recover when the environment improves.
    //
    // constexpr FloatType a_p_recovery = 0.1;

    // const auto a_target = static_cast<double>(
    //     current_a_e
    //     + (a_p_recovery * (GET_PROPERTY(particle_var::a_p) - current_a_e)));
    //

    const FloatType r = 0.2;
    const auto satisfaction = current_a_e / GET_PROPERTY(particle_var::a_p);
    const auto a_target = static_cast<double>(
        current_a_e + r * satisfaction * (currernt_a_max - current_a_e)

    );

    // const double average = Kokkos::log(a_target) - sigma * sigma / 2;

    const double sigma = Self::sigma_log_inheritance;

    //
    //
    // Centre of the redistribution.
    // The log-normal distribution is centred on a_e, allowing a_p
    // to naturally follow environmental improvements. Even when
    // a_e == a_p, the distribution retains a non-zero probability
    // of producing a higher a_p, allowing gradual lineage recovery.
    const double average = Kokkos::log(a_target) - sigma * sigma / 2;
    const auto dist = MC::Distributions::LogNormal<double>(average, sigma);

    auto gen = random_pool.get_state();
    const auto ap_gen_1 = static_cast<FloatType>(dist.draw(gen));
    const auto ap_gen_2 = static_cast<FloatType>(dist.draw(gen));
    const FloatType lmax1 = local_l.draw(gen);
    const FloatType lmax2 = local_l.draw(gen);
    random_pool.free_state(gen);

    const FloatType a_up = 1. * currernt_a_max;
    // Clamped to [a_p_min, a_max]
    const auto ap_1 = Kokkos::clamp(ap_gen_1, ap_min, a_up);
    const auto ap_2 = Kokkos::clamp(ap_gen_2, ap_min, a_up);

    GET_PROPERTY(particle_var::a_p) = ap_1;
    GET_PROPERTY(particle_var::l_max) = lmax1;
    GET_PROPERTY_FROM(idx2, buffer_arr, particle_var::a_p) = ap_2;
    GET_PROPERTY_FROM(idx2, buffer_arr, particle_var::l_max) = lmax2;
  }

  CHECK_MODEL(Acetate)

} // namespace Models

#endif
