#ifndef __MODEL_MONOD_HPP__
#define __MODEL_MONOD_HPP__

#include <Kokkos_MathematicalConstants.hpp>
#include <common/execinfo.hpp>
#include <mc/alias.hpp>
#include <mc/macros.hpp>
#include <mc/prng/prng_extension.hpp>
#include <mc/traits.hpp>
#include <models/utils.hpp>
// #include <optional>

namespace Models
{

  /**
   * @brief Simplified Monod model for glucose consumption and biomass growth
   *
   * This model links glucose consumption and biomass growth using the Monod
   * equation. It models biomass growth through cell elongation for rod-shaped
   * strains, and cell division is assumed to be deterministic. The primary
   * purpose of this model is for validation and to demonstrate how the
   * framework operates without requiring the typical formation. Instead, it
   * focuses on the core dynamics of glucose consumption and biomass growth
   * through the Monod law.
   */
  struct Monod
  {
    /**
     * @brief Enumeration for the Monod model variables
     *
     * This enum represents the different variables used in the Monod model.
     * These variables do not strictly correspond to the state vector (xi), as
     * some are auxiliary variables (e.g., phi_s_c) not part of the primary
     * state. The Monod factor is used to convert the growth rate into
     * elongation rates.
     */
    enum class particle_var : int
    {
      l = 0, ///< Length of the cell
      l_max, ///< Maximum cell length (assumed constant for all cells)
      mu_p,  ///< Maximum specific growth rate (potential growth rate)
      mue,   ///< Effective growth rate (used for export purposes only)
      _init_only_cell_lenghtening, ///< Factor for converting growth rate into
                                   ///< elongation rate
      phi_s_c,                     ///< Instantaneous glucose consumption rate
      __COUNT__ ///< Helper for determining the size of the variable list
    };
    // Monod model consumes only glucose
    MODEL_CONSTANT std::size_t n_c = 1;
    // clang-format off
    static constexpr std::size_t n_var = INDEX_FROM_ENUM(particle_var::__COUNT__);
    static constexpr std::string_view name = "monod";
    using uniform_weight = std::true_type; // Using type alias
    using Self = Monod;
    using FloatType = float;

    using SelfParticle = MC::ParticlesModel<Self::n_var, Self::FloatType>;
    using SelfContribs = MC::ParticlesContribs<Self::n_c, Self::FloatType>;
    /// Initial population, read on the host by get_config()
    /// (BIOMC_MONOD_SYNCHRO): 1 synchronous, 0 asynchronous,
    using Config = FloatType;


    /**
    * @brief Model constants used in biomass growth and cell elongation
    *
    * These constants define various parameters for the model, including maximum growth rates,
    * cell size, and other metabolic factors. The units are specified in meters (m) unless otherwise indicated.
    */
    MODEL_CONSTANT FloatType y_s_x = 2;                ///< Specific yield of biomass per unit substrate (m)
    MODEL_CONSTANT FloatType mu_max = 0.77 / 3600.;    ///< Maximum specific growth rate (1/s), converted from per hour
    MODEL_CONSTANT FloatType tau_meta = 1. / mu_max;   ///< Metabolic time constant (s), inverse of max growth rate
    MODEL_CONSTANT FloatType l_max_m = 2e-6;           ///< Maximum cell length (m)
    MODEL_CONSTANT FloatType l_min_m = l_max_m / 2.;   ///< Minimum cell length (m), half of maximum length
    MODEL_CONSTANT FloatType k_s = 1e-3;               ///< Monod constant for substrate concentration (m)
    MODEL_CONSTANT FloatType d_m = 0.6e-6;             ///< Cell diameter (m)
    MODEL_CONSTANT FloatType lin_density =
        c_linear_density(static_cast<FloatType>(1000), d_m); ///< Linear density of the biomass (kg/m), calculated from cell diameter
    // clang-format on

    /// Host side, see Config. Defined in config_loader.cpp
    static Config get_config(const ExecInfo& info, std::size_t n);

    KOKKOS_INLINE_FUNCTION static void
    init([[maybe_unused]] const MC::pool_type& random_pool,
         [[maybe_unused]] std::size_t idx,
         [[maybe_unused]] const SelfParticle& arr,
         const Config& synchro)
    {
      const auto [l0, mu] = MC::sample_random_variables(
          random_pool,
          [synchro](auto& gen)
          {
            // synchronous: a = 0, l_min; asynchronous: uniform age, i.e.
            // uniform length (linear elongation)
            const FloatType u = (synchro != 0) ? 0.F : gen.frand(0.F, 1.F);
            const auto l0 = l_min_m + u * (l_max_m - l_min_m);
            const auto mu = mu_max; // Set maximal for each cell mu_p
            return std::make_tuple(l0, mu);
          });

      GET_PROPERTY(particle_var::l) = l0;
      GET_PROPERTY(particle_var::l_max)
          = l_max_m; // Set the same length for everyone
      GET_PROPERTY(particle_var::mu_p) = mu_max;

      // born at l_max/2, divides at l_max
      // Need to be changed if division criteria is changed
      constexpr auto dl = l_max_m / 2.;

      // Monod factor to convert growth rate into elongation, it assumes
      // doubling in mass during generation time G=ln(2)/mu factor= DL/ln(2)
      // comes from mu=ln(2)/G
      GET_PROPERTY(particle_var::_init_only_cell_lenghtening)
          = dl / Kokkos::numbers::ln2;
    }

    KOKKOS_INLINE_FUNCTION static double
    mass([[maybe_unused]] std::size_t idx,
         [[maybe_unused]] const SelfParticle& arr)
    {
      return GET_PROPERTY(Self::particle_var::l) * lin_density; // Rod-shaped
    }

    KOKKOS_INLINE_FUNCTION static MC::Status
    update([[maybe_unused]] const MC::pool_type& random_pool,
           FloatType d_t,
           std::size_t idx,
           const SelfParticle& arr,
           const SelfContribs& arr_contribs,
           const std::size_t position_index,
           const MC::LocalConcentration& c)
    {
      constexpr FloatType inv_tau = 1.0 / tau_meta;

      const auto s = GET_CLAMPED_CONCENTRATION_CAST(FloatType, 0);

      auto& l = GET_PROPERTY(Self::particle_var::l);
      auto& mu_p = GET_PROPERTY(Self::particle_var::mu_p);
      const auto l0
          = GET_PROPERTY(Self::particle_var::_init_only_cell_lenghtening);

      // Instantaneous mu from Monod
      const FloatType mu = mu_max * s / (k_s + s);

      // Efffective growth rate
      const FloatType mu_eff = Kokkos::min(mu_p, mu);
      // Store only for being exported in 1/h
      GET_PROPERTY(Self::particle_var::mue) = mu_eff * 3600.;

      const auto qs = mu_eff * l0;

      // Contributions
      // fix 2/12/2026: consumption is proportional to mass but not growth
      // const auto phi_s
      //     = -mu_eff * y_s_x * static_cast<FloatType>(mass(idx, arr));
      const auto phi_s = -qs * y_s_x * lin_density;

      GET_PROPERTY(Self::particle_var::phi_s_c) = phi_s;
      GET_CONTRIBS(0) = phi_s;

      // ODE

      // Lengthening
      l += d_t * qs;

      // Growth rate
      mu_p += d_t * inv_tau * (mu - mu_p);

      return check_div(l, GET_PROPERTY(Self::particle_var::l_max));
    }

    KOKKOS_INLINE_FUNCTION static void
    division([[maybe_unused]] const MC::pool_type& random_pool,
             [[maybe_unused]] std::size_t idx,
             [[maybe_unused]] std::size_t idx2,
             [[maybe_unused]] const SelfParticle& arr,
             [[maybe_unused]] const SelfParticle& buffer_arr)
    {

      //_init_only_cell_lenghtening doesnt need to be redistributed bcause
      // division criteria is the same for each cell then dl remains the same

      // Even if division is deterministic, keep generate way to divide

      /** @note  Important to note that new_current_length is not l_max/2 but
      l/2 This is completly different but as growth is slow and time step has to
      be small it's ok */

      const FloatType current_l = GET_PROPERTY(particle_var::l);
      const FloatType new_current_length = current_l / 2.F;
      GET_PROPERTY(particle_var::l) = new_current_length;

      const FloatType mu_p_value = GET_PROPERTY(particle_var::mu_p);
      const FloatType cell_lenghtening_value
          = GET_PROPERTY(particle_var::_init_only_cell_lenghtening);

      GET_PROPERTY_FROM(idx2, buffer_arr, particle_var::l) = new_current_length;
      GET_PROPERTY_FROM(idx2, buffer_arr, particle_var::l_max) = l_max_m;
      GET_PROPERTY_FROM(idx2, buffer_arr, particle_var::mu_p) = mu_p_value;
      GET_PROPERTY_FROM(
          idx2, buffer_arr, particle_var::_init_only_cell_lenghtening)
          = cell_lenghtening_value;
    }

    static std::vector<std::string_view>
    names()
    {
      return { "length", "mu", "mu_eff" };
    }

    static std::vector<std::size_t>
    get_number()
    {
      return { INDEX_FROM_ENUM(particle_var::l),
               INDEX_FROM_ENUM(particle_var::mu_p),
               INDEX_FROM_ENUM(particle_var::mue) };
    }

    static std::vector<std::string_view>
    species()
    {
      return { "S" };
    }
  };

  CHECK_MODEL(Monod)
} // namespace Models
#endif
