#ifndef __PARTICLES_CONTAINER_HPP__
#define __PARTICLES_CONTAINER_HPP__

#include "Kokkos_Macros.hpp"
#include <Kokkos_Core.hpp>
#include <biocma_cst_config.hpp>
#include <cmath>
#include <common/common.hpp>
#include <common/env_var.hpp>
#include <common/execinfo.hpp>
#include <common/has_serialize.hpp>
#include <cstdint>
#include <mc/alias.hpp>
#include <mc/first_touch.hpp>
#include <mc/prng/prng.hpp>
#include <mc/traits.hpp>

#include <Kokkos_Sort.hpp>
#include <sorting/Kokkos_BinSortPublicAPI.hpp>
#include <sorting/impl/Kokkos_CopyOpsForBinSortImpl.hpp>
#include <sorting/impl/Kokkos_SortByKeyImpl.hpp>
#include <stdexcept>
#include <utility>
namespace MC
{

  struct RuntimeParameters
  {
    uint64_t minimum_dead_particle_removal{};
    double buffer_ratio{};
    double allocation_factor = {};
    double shrink_ratio{};
    double dead_particle_ratio_threshold{};

    template <class Archive>
    void
    serialize(Archive& ar)
    {
      ar(minimum_dead_particle_removal,
         buffer_ratio,
         allocation_factor,
         shrink_ratio,
         dead_particle_ratio_threshold);
    }
  };

  /**
   * @brief Main owning object for Monte-Carlo particles.
   *
   * This class is responsible for managing and owning containers related to
   * particles, providing access to them for processing in a Monte-Carlo
   * simulation. It uses a templated model to define the behavior and properties
   * of the particles.
   *
   * @tparam Model The particle model type used for defining the behavior and
   * properties of the particles.
   */
  template <ModelType Model> class ParticlesContainer
  {
  public:
    using UsedModel = Model;

    /**
     * @brief Alias for the model used by the container.
     */
    explicit ParticlesContainer(RuntimeParameters rt_param,
                                std::size_t n_particle,
                                KernelDispatchOptions kernel_opts = {});
    ParticlesContainer(); //=default;
    /**
     * @brief Default copy and move constructors and assignment operators.
     */
    ParticlesContainer(const ParticlesContainer&) = default;
    ParticlesContainer(ParticlesContainer&&) = default;
    ParticlesContainer& operator=(const ParticlesContainer&) = default;
    ParticlesContainer& operator=(ParticlesContainer&&) = default;

    /**
     * @brief Default destructor.
     */
    ~ParticlesContainer() = default;

    // NOLINTBEGIN(cppcoreguidelines-non-private-member-variables-in-classes)
    Model::SelfParticle model;
    Model::SelfContribs contribs;

    MC::ParticlePositions position;
    MC::ParticleStatus status;
    ParticleWeigths<typename Model::FloatType> weights;
    ParticleRefTime t_ref;
    // NOLINTEND(cppcoreguidelines-non-private-member-variables-in-classes)

    /**
     * @brief Get the contribution if particle at index idx
     * @tparam CviewType: view type fo contribution
     */
    // template <typename CviewType>
    // KOKKOS_INLINE_FUNCTION void
    // get_contributions(const std::size_t idx,
    //                   const CviewType& contributions) const
    // {
    //   if (begin < end)
    //   {
    //     static_assert(ConstWeightModelType<Model>,
    //                   "ModelType: Constapply_weight()");

    //     const double weight = get_weight(idx);
    //     const auto pos = position(idx);
    //     auto access = contributions.access();

    //     for (int i = begin; i < end; ++i)
    //     {
    //       const int rel = i - begin;
    //       access(rel, pos) += weight * model(idx, i);
    //     }
    //   }
    // }

    /**
     * @brief Reserve a buffer slot for the division of particle idx1.
     *
     *
     * @param idx1 index of the particle
     * @return true if a slot was reserved, false if the buffer is full.
     */
    [[nodiscard]] KOKKOS_INLINE_FUNCTION bool
    register_division(std::size_t idx1) const;

    /**
     * @brief Perform the division registered in buffer slot idx2.
     *
     * Invokes `Model::division` on the registered particle, the new particle
     * is written in slot idx2.
     *
     * @param random_pool The random number generator pool for stochastic
     * operations.
     * @param idx2 The buffer slot, lower than `n_division()`.
     */
    KOKKOS_INLINE_FUNCTION void
    handle_division(MC::ParticleRefTime::value_type absolute_time,
                    const MC::pool_type& random_pool,
                    std::size_t idx2) const;

    /**
     * @brief Number of divisions registered in the buffer
     */
    [[nodiscard]] std::size_t n_division() const;

    /**
     * @brief Number of divisions that did not get a buffer slot
     */
    [[nodiscard]] std::size_t n_division_overflow() const;

    /**
     * @brief Return the particle weight
     */
    [[nodiscard]] KOKKOS_INLINE_FUNCTION Model::FloatType
    get_weight(std::size_t idx) const;

    // HOST

    /**
     * @brief Clean all the non-idle particle even if number smaller than
     * threshold
     */
    void force_remove_dead();

    /**
     * @brief Insert particle buffer into the main container
     */
    void merge_buffer(MC::ParticleRefTime::value_type absolute_time);

    /**
     * @brief Save data into ar for serialization
     */
    template <class Archive> void save(Archive& ar) const;

    /**
     * @brief Load data from ar for deserialization
     */
    template <class Archive> void load(Archive& ar);

    /**
     * @brief Get the allocation factor
     */
    [[nodiscard]] double get_allocation_factor() const noexcept;

    /**
     * @brief Returns the total number of elements the container can hold
     * without reallocating.
     */
    [[nodiscard]] std::size_t capacity() const noexcept;

    /**
     * @brief Returns the total number of non-idlde particle
     */
    [[nodiscard]] std::size_t get_inactive() const noexcept;

    /**
     * @brief Update the number of non-idle particle and remove if total number
     * exceeds threshold
     * May call : remove_inactive_particles
     */
    void update_and_remove_inactive(std::size_t out, std::size_t dead);

    /**
     * @brief Gets the number of particles in the container.
     *
     * @return The number of particles currently in the to_process
     * container.
     */
    [[nodiscard]] KOKKOS_INLINE_FUNCTION std::size_t n_particles() const;

    void change_runtime(RuntimeParameters&& parameters) noexcept;

    void _sort(size_t n_c);

    /**
     * @brief Removes inactive particles from the container.
     *
     * This function handles the removal of inactive particles based on the
     * specified count. Depending on the number of particles to remove, it may:
     *   - Shrink the container (i.e reallocate memory if necessary),
     *   - Do nothing if no removal is required,
     *   - Throw an error if `to_remove` is invalid (e.g., out of bounds or
     * incoherent),
     *   - Move an active particle to the position of the removed inactive
     * particle to reduce fragmentation.
     * @note: inactive_counter is updated at after remove
     *
     * @param to_remove The number of inactive particles to remove.
     * @throws std::runtime_error If `to_remove` is incoherent or exceeds valid
     * bounds.
     */
    void remove_inactive_particles(std::size_t to_remove);

// FIXME: used only in unit test
#ifndef NDEBUG
    [[maybe_unused]] [[nodiscard]] auto get_buffer_index() const;
#endif

  private:
    Model::SelfParticle buffer_model;
    ParticlePositions buffer_position;
    Kokkos::View<uint64_t, Kokkos::SharedSpace> buffer_index;
    std::size_t n_allocated_elements;
    uint64_t n_used_elements;
    std::size_t inactive_counter;
    /// Only m_p_p_team_move is used: the particle arrays are first-touched
    /// with the same decomposition the move kernel walks them with.
    KernelDispatchOptions kernel_options{};

    void __allocate_buffer__();
    void _resize(std::size_t new_size, bool force = false);
    RuntimeParameters rt_params;
    // FIXME
  public:
    // int begin;
    // int end;

    // int begin;
    // int end;
  };

} // namespace MC

/*
 * IMPLEMENTATION
 */
namespace MC
{
  namespace
  {

    using TeamPolicy = Kokkos::TeamPolicy<ComputeSpace>;
    using TeamMember = TeamPolicy::member_type;

    /**
     * @brief Functor for parallel particle removal and compaction
     *
     * Dead particles can be anywhere. After compaction n_used is
     * new_size = n_used - n_inactive
     * The buffer  is split in:
     *  - head [0, new_size)      : with non-idle
     *  - tail [new_size, n_used) : idle -> dropped
     * Dead particles in the tail are simply dropped. Holes in the head are
     * filled with the idle particles of the tail,
     * by construction
     * (n_inactive = dead_head + dead_tail = dead_tail + idle_tail).
     *
     * 1. TagFindSource, scan over the tail: k-th idle particle -> source(k)
     * 2. TagFillGap, scan over the head: k-th hole <- source(k)
     * Head and tail are disjoint: no atomic, result independent of the
     * execution order.
     */
    template <ModelType M> struct CompactParticlesFunctor
    {
      struct TagFindSource
      {
      };
      struct TagFillGap
      {
      };

      CompactParticlesFunctor(MC::ParticleStatus _status,
                              M::SelfParticle _model,
                              M::SelfContribs _contribs,
                              MC::ParticlePositions _position,
                              MC::ParticleRefTime _t_ref,
                              std::size_t _new_size,
                              std::size_t _n_inactive)
          : status(std::move(_status)), model(std::move(_model)),
            contribs(std::move(_contribs)), position(std::move(_position)),
            t_ref(std::move(_t_ref)),
            source(Kokkos::view_alloc(Kokkos::WithoutInitializing,
                                      "compact_source"),
                   _n_inactive),
            new_size(_new_size)
      {
      }

      KOKKOS_INLINE_FUNCTION void
      operator()(TagFindSource /*tag*/,
                 const std::size_t i,
                 std::size_t& update,
                 const bool final) const
      {
        const std::size_t idx = new_size + i;
        const bool is_idle = (status(idx) == MC::Status::Idle);
        if (final && is_idle)
        {
          source(update) = idx;
        }
        update += is_idle ? 1 : 0;
      }

      KOKKOS_INLINE_FUNCTION void
      operator()(TagFillGap /*tag*/,
                 const std::size_t i,
                 std::size_t& update,
                 const bool final) const
      {
        const bool is_inactive = (status(i) != MC::Status::Idle);
        if (final && is_inactive)
        {
          const std::size_t src = source(update);

          position(i) = position(src);

          for (std::size_t i_properties = 0; i_properties < M::n_var;
               ++i_properties)
          {
            model(i, i_properties) = model(src, i_properties);
          }

          for (std::size_t i_c = 0; i_c < M::n_c; ++i_c)
          {
            contribs(i, i_c) = contribs(src, i_c);
          }

          t_ref(i, 0) = t_ref(src, 0);
          t_ref(i, 1) = t_ref(src, 1);
          status(i) = MC::Status::Idle;
        }
        update += is_inactive ? 1 : 0;
      }

      MC::ParticleStatus status;
      M::SelfParticle model;
      M::SelfContribs contribs;
      MC::ParticlePositions position;
      MC::ParticleRefTime t_ref;
      Kokkos::View<std::size_t*, ComputeSpace> source;
      std::size_t new_size;
    };

    /**
     * @brief Copies particle data from a buffer to the main container in
     * parallel.
     *
     * TagRow copies the model properties over a 2D (particle, property)
     * range; TagScalar copies the position and resets the time over a 1D
     * (particle) range.
     */
    template <ModelType M> struct InsertFunctor
    {
      InsertFunctor(double _current_time,
                    std::size_t _original_size,
                    M::SelfParticle _model,
                    MC::ParticlePositions _position,
                    MC::ParticleStatus _status,
                    MC::ParticleRefTime _t_ref,
                    M::SelfParticle _buffer_model,
                    MC::ParticlePositions _buffer_position)
          : current_time(_current_time), original_size(_original_size),
            model(std::move(_model)), t_ref(std::move(_t_ref)),
            position(std::move(_position)), status(std::move(_status)),
            buffer_model(std::move(_buffer_model)),
            buffer_position(std::move(_buffer_position))
      {
      }
      struct TagRow
      {
      };
      struct TagScalar
      {
      };

      KOKKOS_INLINE_FUNCTION
      void
      operator()(TagRow, const std::size_t i, const std::size_t j) const
      {
        model(original_size + i, j) = buffer_model(i, j);
      }

      KOKKOS_INLINE_FUNCTION
      void
      operator()(TagScalar, const std::size_t i) const
      {
        position(original_size + i) = buffer_position(i);

        // Slots after n_used keep the status of removed particles
        status(original_size + i) = MC::Status::Idle;

        // Actually needs buffer to store mother's hydraulic time
        // But set new hydraulic time to 0 to not create new buffer a save
        // memory usage
        t_ref(original_size + i, 0) = current_time;
        t_ref(original_size + i, 1) = current_time;
      }
      double current_time;
      std::size_t original_size;
      M::SelfParticle model;
      MC::ParticleRefTime t_ref;
      MC::ParticlePositions position;
      MC::ParticleStatus status;
      M::SelfParticle buffer_model;
      MC::ParticlePositions buffer_position;
    };

  }; // namespace

  template <ModelType Model>
  [[nodiscard]] KOKKOS_INLINE_FUNCTION std::size_t
  ParticlesContainer<Model>::n_particles() const
  {
    return n_used_elements;
  };

  template <ModelType Model>
  [[nodiscard]] std::size_t
  ParticlesContainer<Model>::get_inactive() const noexcept
  {
    return inactive_counter;
  }

  template <ModelType Model>
  void
  ParticlesContainer<Model>::force_remove_dead()
  {
    this->remove_inactive_particles(this->inactive_counter);
  }
#ifndef NDEBUG

  template <ModelType Model>
  [[maybe_unused]] [[nodiscard]] auto
  ParticlesContainer<Model>::get_buffer_index() const
  {
    return buffer_index();
  }
#endif

  template <ModelType Model>
  [[nodiscard]] double
  ParticlesContainer<Model>::get_allocation_factor() const noexcept
  {
    return rt_params.allocation_factor;
  }

  template <ModelType Model>
  [[nodiscard]] std::size_t
  ParticlesContainer<Model>::capacity() const noexcept
  {
    return n_allocated_elements;
  }

  template <ModelType Model>
  template <class Archive>
  void
  ParticlesContainer<Model>::load(Archive& ar)
  {
    // Basically store everything that is usefull
    ar(n_allocated_elements, n_used_elements, rt_params);

    // Allocation is done in the deserialize
    deserialize_view(ar, weights);
    deserialize_view(ar, position);
    deserialize_view(ar, status);
    deserialize_view(ar, model);
    deserialize_view(ar, t_ref);

    if (Model::n_var != model.extent(1))
    {
      throw std::runtime_error(
          "Error when deserialze, model number of property mismatch");
    }

    // contribs is not serialized and is rewritten every step: allocate, don't
    // copy
    Kokkos::realloc(this->contribs, n_allocated_elements, Model::n_c);
#ifndef NDEBUG
    Kokkos::printf("ParticlesContainer::load: Check if load_tuning_constant "
                   "works with different value");
#endif

    __allocate_buffer__(); // Dont forget to allocate buffer
  }

  template <ModelType Model>
  template <class Archive>
  void
  ParticlesContainer<Model>::save(Archive& ar) const
  {

    // Basically store everything that is usefull
    ar(n_allocated_elements, n_used_elements, rt_params);
    serialize_view(ar, weights);
    serialize_view(ar, position);
    serialize_view(ar, status);
    serialize_view(ar, model);
    serialize_view(ar, t_ref);
  }

  template <ModelType Model>
  void
  ParticlesContainer<Model>::update_and_remove_inactive(const std::size_t out,
                                                        const std::size_t dead)
  {
    // Actually out particle and dead ones are just inactive
    inactive_counter += out;
    inactive_counter += dead;

    const auto _threshold = std::max(
        rt_params.minimum_dead_particle_removal,
        static_cast<uint64_t>(static_cast<double>(n_used_elements)
                              * rt_params.dead_particle_ratio_threshold));

    if (inactive_counter > _threshold)
    {
      this->remove_inactive_particles(inactive_counter);
    }
  }

  template <ModelType Model>
  KOKKOS_INLINE_FUNCTION bool
  ParticlesContainer<Model>::register_division(std::size_t idx1) const
  {
    const auto idx2 = Kokkos::atomic_fetch_add(&buffer_index(), 1);
    if (idx2 < buffer_position.extent(0))
    {
      // Warning: in position we first store the idx of the mother
      buffer_position(idx2) = idx1;
      return true;
    }
    return false;
  }

  template <ModelType Model>
  KOKKOS_INLINE_FUNCTION void
  ParticlesContainer<Model>::handle_division(
      const MC::ParticleRefTime::value_type absolute_time,
      const MC::pool_type& random_pool,
      std::size_t idx2) const
  {
    // Warning: in position we first store the idx of the mother
    // idx1 is the index of the mother of the newborn idx2
    const std::size_t idx1 = buffer_position(idx2);
    Model::division(random_pool, idx1, idx2, model, buffer_model);
    // Warning: put the real poisition of the newbordel cell
    buffer_position(idx2) = position(idx1);
    t_ref(idx1, 1) = absolute_time;
  }

  template <ModelType Model>
  [[nodiscard]] std::size_t
  ParticlesContainer<Model>::n_division() const
  {
    return Kokkos::min(buffer_index(), buffer_position.extent(0));
  }

  template <ModelType Model>
  [[nodiscard]] std::size_t
  ParticlesContainer<Model>::n_division_overflow() const
  {
    return buffer_index() - n_division();
  }

  template <ModelType Model>
  void
  ParticlesContainer<Model>::merge_buffer(
      const MC::ParticleRefTime::value_type absolute_time)
  {
    PROFILE_SECTION("ParticlesContainer::merge_buffer")
    const auto original_size = n_used_elements;
    // if buffer is full, buffer_index can be bigger than extent
    const auto n_add_item = Kokkos::min(buffer_index(), buffer_model.extent(0));
    if (n_add_item == 0)
    {
      return;
    }
    _resize(original_size + n_add_item);
    using functor_type = InsertFunctor<Model>;
    const functor_type functor(absolute_time,
                               original_size,
                               model,
                               position,
                               status,
                               t_ref,
                               buffer_model,
                               buffer_position);

    Kokkos::parallel_for("insert_merge_rows",
                         Kokkos::MDRangePolicy<typename functor_type::TagRow,
                                               ComputeSpace,
                                               Kokkos::Rank<2>>(
                             { 0, 0 },
                             { static_cast<int64_t>(n_add_item),
                               static_cast<int64_t>(Model::n_var) }),
                         functor);

    Kokkos::parallel_for(
        "insert_merge_scalars",
        Kokkos::RangePolicy<typename functor_type::TagScalar, ComputeSpace>(
            0, n_add_item),
        functor);

    buffer_index() = 0;
    n_used_elements += n_add_item;
    __allocate_buffer__();
  }

  template <ModelType Model>
  void
  ParticlesContainer<Model>::_resize(std::size_t new_size, bool force)
  {
    PROFILE_SECTION("ParticlesContainer::_resize")

    // Ensure new_size is greater than zero
    if (new_size > 0)
    {
      // Determine if resizing is necessary based on the condition
      if (new_size > n_allocated_elements || force)
      {
        // Calculate the new allocated size
        const auto new_allocated_size = static_cast<std::size_t>(std::ceil(
            static_cast<double>(new_size) * rt_params.allocation_factor));

        // Update the allocated size
        n_allocated_elements = new_allocated_size;

        // Perform the resizing on all relevant data containers.
        // resize_first_touch, not Kokkos::resize: same result, but the pages
        // of the live range [0, new_size) for correct first touch
        const auto npt = kernel_options.m_p_p_team_move;
        resize_first_touch(position, n_allocated_elements, new_size, npt);
        resize_first_touch(
            model, n_allocated_elements, new_size, npt, Model::n_var);
        // contribs is rewritten every step before it is read, so its previous
        // contents do not need preserving -- only its placement matters.
        resize_first_touch(
            contribs, n_allocated_elements, new_size, npt, Model::n_c);
        resize_first_touch(status, n_allocated_elements, new_size, npt);
        resize_first_touch(t_ref, n_allocated_elements, new_size, npt);

        // Handle resizing for weights based on model type
        if constexpr (ConstWeightModelType<Model>)
        {
          Kokkos::resize(weights,
                         1); // Fixed size for ConstWeightModelType
        }
        else
        {
          Kokkos::resize(weights, n_allocated_elements);
        }
      }
    }
  }

  template <ModelType Model>
  void
  ParticlesContainer<Model>::__allocate_buffer__()
  {
    PROFILE_SECTION("ParticlesContainer::__allocate_buffer__")

    const auto required_buffer_size = static_cast<std::size_t>(
        std::ceil(rt_params.buffer_ratio * n_allocated_elements));

    if (buffer_position.extent(0) < required_buffer_size)
    {
      // Realloc because not needed to keep buffer as it has been copied.
      // The buffer is written by whichever team creates the new particle, so
      // touch it the same way the container itself is touched.
      const auto npt = kernel_options.m_p_p_team_move;
      resize_first_touch(
          buffer_position, required_buffer_size, required_buffer_size, npt);
      resize_first_touch(buffer_model,
                         required_buffer_size,
                         required_buffer_size,
                         npt,
                         Model::n_var);
      buffer_index() = 0;
    }
  }

// NOLINTBEGIN
#define alloc_without_init(name)                                               \
  Kokkos::view_alloc(Kokkos::WithoutInitializing, name)
  // NOLINTEND

  template <ModelType M>
  ParticlesContainer<M>::ParticlesContainer(RuntimeParameters rt_param,
                                            std::size_t n_particle,
                                            KernelDispatchOptions kernel_opts)
      : model(alloc_without_init("particle_model"), 0, 0),

        contribs(alloc_without_init("particle_contribs"), 0),
        position(alloc_without_init("particle_position"), 0),
        status(alloc_without_init("particle_status"), 0),
        weights(alloc_without_init("particle_weigth"), 0),
        t_ref(alloc_without_init("particle_reference_time"), 0),
        buffer_model("buffer_particle_model", 0),
        buffer_position("buffer_particle_position", 0),
        buffer_index("buffer_index"), n_allocated_elements(0),
        n_used_elements(n_particle), inactive_counter(0),
        kernel_options(kernel_opts), rt_params(rt_param)
  {

    // load_tuning_constant();

    if (n_particle != 0)
    {
      _resize(n_particle);
      __allocate_buffer__();
    }
  }

  template <ModelType M>
  ParticlesContainer<M>::ParticlesContainer()
      : ParticlesContainer(RuntimeParameters{}, 0, KernelDispatchOptions{})
  {
  }

  template <ModelType M>
  void
  ParticlesContainer<M>::remove_inactive_particles(std::size_t to_remove)
  {

    PROFILE_SECTION("ParticlesContainer::remove_inactive_particles")
    if (to_remove == 0)
    {
      return;
    }

    if (to_remove > n_used_elements)
    {
      throw std::runtime_error(
          "remove_inactive_particles: Error in kernel cannot remove more "
          "element than existing");
    }

    // to_remove only triggers the compaction but the real reference is based on
    // status we expect to_remove=n_inactive but this operation reduces
    // potential bugs and do not cost a lot right now
    const auto _status = status;
    std::size_t n_inactive = 0;
    Kokkos::parallel_reduce(
        "count_inactive",
        Kokkos::RangePolicy<ComputeSpace>(0, n_used_elements),
        KOKKOS_LAMBDA(const std::size_t i, std::size_t& count) {
          count += (_status(i) != MC::Status::Idle) ? 1 : 0;
        },
        n_inactive);

    if (n_inactive == 0)
    {
      return;
    }

    const auto new_used_item = n_used_elements - n_inactive;

    using functor_type = CompactParticlesFunctor<M>;
    const functor_type functor(
        status, model, contribs, position, t_ref, new_used_item, n_inactive);

    Kokkos::parallel_scan(
        "compact_find_source",
        Kokkos::RangePolicy<typename functor_type::TagFindSource, ComputeSpace>(
            0, n_inactive),
        functor);

    Kokkos::parallel_scan(
        "compact_fill_gap",
        Kokkos::RangePolicy<typename functor_type::TagFillGap, ComputeSpace>(
            0, new_used_item),
        functor);

    Kokkos::fence();
    KOKKOS_ASSERT(this->position.extent(0) == n_allocated_elements);
    KOKKOS_ASSERT(this->contribs.extent(0) == n_allocated_elements);
    KOKKOS_ASSERT(this->model.extent(0) == n_allocated_elements);
    KOKKOS_ASSERT(this->status.extent(0) == n_allocated_elements);

    n_used_elements = new_used_item;
    const bool do_shrink = n_used_elements <= static_cast<std::size_t>(
                               rt_params.shrink_ratio * n_allocated_elements);

    if (do_shrink)
    {
      // force to true if we want to shrink
      _resize(n_used_elements * rt_params.allocation_factor, true);
    }
    inactive_counter
        = (inactive_counter > n_inactive) ? inactive_counter - n_inactive : 0;
  }

  template <ModelType M>
  [[nodiscard]] KOKKOS_INLINE_FUNCTION M::FloatType
  ParticlesContainer<M>::get_weight(const std::size_t idx) const
  {
    if constexpr (ConstWeightModelType<M>)
    {
      return weights(0);
    }
    else
    {
      return weights(idx);
    }
  }

  template <ModelType M>
  void
  ParticlesContainer<M>::change_runtime(RuntimeParameters&& parameters) noexcept
  {
    this->rt_params = parameters;
  }

  template <ModelType M>
  void
  ParticlesContainer<M>::_sort(std::size_t n_c)
  {
    (void)n_c;

    // PROFILE_SECTION("SORT")
    // // const auto N = n_used_elements;
    const int bin_size = 2048;

    const auto sn
        = Kokkos::subview(position, std::pair<int, int>(0, n_used_elements));

    using ExecSpace = Kokkos::DefaultExecutionSpace;
    using view_type = decltype(position);
    auto binop = Kokkos::BinOp1D<view_type>(bin_size, 0, n_c);

    auto sorter = Kokkos::BinSort<view_type, decltype(binop)>(
        ExecSpace(), sn, binop, true);
  }

} // namespace MC

#endif
