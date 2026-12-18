#include <api/api.hpp>
#include <api/api_raw.h>
#include <api/results.hpp>
#include <common/console.hpp>
#include <cstddef>
#include <cstdlib>
#include <memory>
#include <optional>
#include <pybind11/cast.h>
#include <pybind11/detail/common.h>
#include <pybind11/gil.h>
#include <pybind11/pybind11.h>
#include <pybind11/pytypes.h>
#include <simulation/feed_descriptor.hpp>
#include <simulation/mass_transfer.hpp>
#include <stdexcept>
#include <string>
// TODO check if we can really remove these headers
// #include <core/scalar_factory.hpp>
// #include <tuple>
// #include <exception>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
// #include <sys/select.h>
namespace py = pybind11;

namespace
{
  std::string
  wrap_repr(const wrap_c_param_t& m)
  {
    char* repr = nullptr;
    repr_user_param(&m, &repr); // This function perform dynamic allocation
    std::string result(repr);   // Create a std::string from the char*
    free(repr);                 // NOLINT free the allocated memory
    return result;              // Return the string representation
  }

  namespace PythonBindings
  {
    auto
    init_handle(const std::vector<std::string>& args,
                std::optional<std::size_t> sim_id)
    {
      std::vector<const char*> c_args;
      c_args.reserve(args.size());
      for (const auto& arg : args)
      {
        c_args.push_back(arg.c_str());
      }
      auto opt
          = Api::SimulationInstance::init(static_cast<int>(c_args.size()),
                                          const_cast<char**>(c_args.data()),
                                          sim_id);
      if (opt.has_value())
      {

        auto* ptr = opt.value().release();
        // Set logger only if host rank
        if (ptr->get_exec_info().current_rank == 0)
        {
          auto logger = std::make_shared<IO::Console>();
          logger->toggle_all();
          ptr->set_logger(logger);
        }

        return std::shared_ptr<Api::SimulationInstance>(ptr);
      }
      throw std::runtime_error("Simulation handle initialisation failed");
    }

    void
    exec(std::shared_ptr<Api::SimulationInstance>& handle)
    {
      pybind11::gil_scoped_release release; // TODO check if really usefull ?
      const auto ret = handle->exec();
      pybind11::gil_scoped_acquire acquire;
      if (ret.invalid())
      {
        throw std::runtime_error(ret.get());
      }
    }

    void
    apply(std::shared_ptr<Api::SimulationInstance>& handle, bool to_load)
    {
      const auto rc = handle->apply(to_load);

      if (rc.invalid())
      {
        throw std::runtime_error(rc.get());
      }
    }

    auto
    register_cma_path(std::shared_ptr<Api::SimulationInstance>& handle,
                      const std::string& cma_path)
    {

      const auto rc = handle->register_cma_path(cma_path);
      if (rc.invalid())
      {
        throw std::runtime_error(rc.get());
      }
    }

    void
    set_initialiser_from_data(std::shared_ptr<Api::SimulationInstance>& handle,
                              std::size_t n_species,
                              const py::array_t<double_t>&& py_liquid,
                              std::optional<py::array_t<double_t>>&& py_gas)

    {
      auto buf = py_liquid.request();
      std::span<double> data(static_cast<double*>(buf.ptr), buf.size);
      std::vector<double> liq(data.begin(), data.end());

      std::optional<std::vector<double>> gas = std::nullopt;
      if (py_gas.has_value())
      {
        auto buf = py_gas->request();
        std::span<double> data(static_cast<double*>(buf.ptr), buf.size);
        gas = std::vector<double>(data.begin(), data.end());
      }

      auto rc = handle->register_scalar_initiazer(Core::ScalarFactory::FullCase(
          n_species, std::move(liq), std::move(gas)));

      if (rc.invalid())
      {
        throw std::runtime_error(rc.get());
      }
    }

    auto
    declare_parameter(auto& m)
    {
      return py::class_<wrap_c_param_t>(m, "UserSimulationParam")
          .def(py::init<>())
          .def_readwrite("final_time", &wrap_c_param_t::final_time)
          .def_readwrite("delta_time", &wrap_c_param_t::delta_time)
          .def_readwrite("force_override", &wrap_c_param_t::force_override)
          .def_readwrite("n_thread", &wrap_c_param_t::n_thread)
          .def_readwrite("number_exported_result",
                         &wrap_c_param_t::number_exported_result)
          .def_readwrite("biomass_initial_concentration",
                         &wrap_c_param_t::biomass_initial_concentration)
          .def_readwrite("number_particle", &wrap_c_param_t::number_particle)
          .def_readwrite("save_serde", &wrap_c_param_t::save_serde)
          .def_readwrite("uniform_particle_init",
                         &wrap_c_param_t::uniform_particle_init)
          .def_readwrite("f_reaction", &wrap_c_param_t::f_reaction)
          .def("__repr__", &wrap_repr)
          // TODO Write unittest
          .def(py::pickle(
              [](const wrap_c_param_t& p) { // __getstate__
                /* Return a tuple that fully encodes the state of the object */
                return py::make_tuple(p.final_time,
                                      p.delta_time,
                                      p.force_override,
                                      p.n_thread,
                                      p.number_exported_result,
                                      p.biomass_initial_concentration,
                                      p.number_particle,
                                      p.save_serde,
                                      p.uniform_particle_init,
                                      p.f_reaction);
              },
              [](const py::tuple& t) { // __setstate__
                constexpr std::size_t n_attributes = 10;
                if (t.size() != n_attributes)
                {
                  throw std::runtime_error("Pickle param invalid state, "
                                           "different number of attributes");
                }

                /* Create a new C++ instance */
                wrap_c_param_t p{};

                // NOLINTBEGIN
                // Be careful using array indexing
                p.final_time = t[0].cast<double>();
                p.delta_time = t[1].cast<double>();
                p.force_override = static_cast<int>(t[2].cast<bool>());
                p.n_thread = t[3].cast<int>();
                p.number_exported_result = t[4].cast<int>();
                p.biomass_initial_concentration = t[5].cast<double>();
                p.number_particle = t[6].cast<int>();
                p.save_serde = t[7].cast<int>();
                p.uniform_particle_init = t[8].cast<int>();
                p.f_reaction = t[9].cast<int>();
                // NOLINTEND
                return p;
              }));
    }

    auto
    register_mixture_composition(
        std::shared_ptr<Api::SimulationInstance>& handle,
        std::vector<std::string> names)
    {

      return handle->register_mixture_composition(names).match(
          [](auto) { return 0; },
          [&](auto err)
          {
            if (handle->get_logger())
            {
              handle->get_logger()->error(err);
            }
            return -1;
          });
    }

  } // namespace PythonBindings

}

PYBIND11_MODULE(handle_module, m) // NOLINT (Pybind11 MACRO)
{
  // Wrapping the Handle structure
  py::class_<Api::SimulationInstance, std::shared_ptr<Api::SimulationInstance>>(
      m, "Handle");

  m.def("get_version", Api::get_version);

  m.def("init_handle",
        PythonBindings::init_handle,
        py::arg("argv"),
        py::arg("simulation_id") = std::nullopt);

  m.def("exec", &PythonBindings::exec);

  m.def("apply", &PythonBindings::apply);

  m.def("i_rank",
        [](std::shared_ptr<Api::SimulationInstance>& handle)
        { return handle->get_exec_info().current_rank; });
  m.def("n_rank",
        [](std::shared_ptr<Api::SimulationInstance>& handle)
        { return handle->get_exec_info().n_rank; });

  m.def("register_result_path", &register_result_path);

  m.def("register_cma_path",
        &PythonBindings::register_cma_path,
        py::arg("handle"),
        py::arg("cma_path"));

  m.def("register_mixture_composition",
        &PythonBindings::register_mixture_composition,
        py::arg("handle"),
        py::arg("names"));

  m.def("register_serde", &register_serde);
  m.def("register_parameters", &register_parameters);
  m.def("register_model_name", &register_model_name);

  m.def("register_initialiser_file_path", &register_initializer_path);

  m.def("make_params",
        &make_params,
        py::arg("biomass_initial_concentration"),
        py::arg("final_time"),
        py::arg("delta_time"),
        py::arg("number_particle"),
        py::arg("number_exported_result"),
        py::arg("save_serde"));

  PythonBindings::declare_parameter(m);

  // Feed

  m.def(
      "set_liquid_feed_constant",
      [](std::shared_ptr<Api::SimulationInstance>& handle,
         double flow,
         double concentration,
         std::size_t species,
         std::size_t position)
      {
        // in and out at same location
        auto fd = Simulation::Feed::FeedFactory::constant(
            flow, concentration, species, position, position, true);
        auto rc = handle->add_feed(fd, Phase::Liquid);

        return static_cast<bool>(rc);
      },
      py::arg("handle"),
      py::arg("flow"),
      py::arg("concentration_value"),
      py::arg("species"),
      py::arg("position"));

  m.def(
      "set_liquid_feed_constant_fed_batch",
      [](std::shared_ptr<Api::SimulationInstance>& handle,
         double flow,
         double concentration,
         std::size_t species,
         std::size_t position)
      {
        // nullpot + false = fedbatch
        auto fd = Simulation::Feed::FeedFactory::constant(
            flow, concentration, species, position, std::nullopt, false);

        auto rc = handle->add_feed(fd, Phase::Liquid);

        return static_cast<bool>(rc);
      },
      py::arg("handle"),
      py::arg("flow"),
      py::arg("concentration_value"),
      py::arg("species"),
      py::arg("position"));

  m.def(
      "set_liquid_feed_constant_with_output",
      [](std::shared_ptr<Api::SimulationInstance>& handle,
         double flow,
         double concentration,
         std::size_t species,
         std::size_t input_position,
         std::size_t output_position)
      {
        auto fd = Simulation::Feed::FeedFactory::constant(flow,
                                                          concentration,
                                                          species,
                                                          input_position,
                                                          output_position,
                                                          true);

        auto rc = handle->add_feed(fd, Phase::Liquid);

        return static_cast<bool>(rc);
      },
      py::arg("handle"),
      py::arg("flow"),
      py::arg("concentration_value"),
      py::arg("species"),
      py::arg("position"),
      py::arg("output_position"));

  m.def(
      "set_gas_feed_constant",
      [](std::shared_ptr<Api::SimulationInstance>& handle,
         double flow,
         double concentration,
         std::size_t species,
         std::size_t position)
      {
        auto fd = Simulation::Feed::FeedFactory::constant(
            flow, concentration, species, position, position, true);
        auto rc = handle->add_feed(fd, Phase::Gas);

        return static_cast<bool>(rc);
      },
      py::arg("handle"),
      py::arg("flow"),
      py::arg("concentration_value"),
      py::arg("species"),
      py::arg("position"));

  m.def(
      "set_gas_feed",
      [](std::shared_ptr<Api::SimulationInstance>& handle,
         double concentration,
         std::size_t species_index,
         std::vector<std::size_t> inlet_i,
         std::vector<double> inlet_f,
         std::vector<std::size_t> outlet_i,
         std::vector<double> outlet_f,
         double tol)
      {
        const auto fd = Simulation::Feed::FeedFactory::gas_feed(concentration,
                                                                species_index,
                                                                inlet_i,
                                                                inlet_f,
                                                                outlet_i,
                                                                outlet_f,
                                                                tol);
        ApiResult rc;
        for (const auto& f : fd)
        {
          rc = handle->add_feed(f, Phase::Gas);
          if (rc.invalid())
          {
            return false;
          }
        }
        return static_cast<bool>(rc);
      },
      py::arg("handle"),
      py::arg("concentration"),
      py::arg("species_index"),
      py::arg("inlet_i"),
      py::arg("inlet_f"),
      py::arg("outlet_i"),
      py::arg("outlet_f"),
      py::arg("tol") = 1e-10);

  m.def(
      "set_gas_feed_constant_with_output",
      [](std::shared_ptr<Api::SimulationInstance>& handle,
         double flow,
         double concentration,
         std::size_t species,
         std::size_t input_position,
         std::size_t output_position)
      {
        auto fd = Simulation::Feed::FeedFactory::constant(flow,
                                                          concentration,
                                                          species,
                                                          input_position,
                                                          output_position,
                                                          true);

        auto rc = handle->add_feed(fd, Phase::Gas);

        return static_cast<bool>(rc);
      },
      py::arg("handle"),
      py::arg("flow"),
      py::arg("concentration_value"),
      py::arg("species"),
      py::arg("position"),
      py::arg("output_position"));

  m.def(
      "set_mtr_auto",
      [](std::shared_ptr<Api::SimulationInstance>& handle)
      {
        auto rc = handle->set_mtr(Simulation::MassTransfer::Type::Auto{});

        return static_cast<bool>(rc);
      },
      py::arg("handle"));

  m.def(
      "set_mtr_flowmap_turbulence",
      [](std::shared_ptr<Api::SimulationInstance>& handle, double db)
      {
        auto rc = handle->set_mtr(
            Simulation::MassTransfer::Type::FlowmapTurbulence{ db });

        return static_cast<bool>(rc);
      },
      py::arg("handle"),
      py::arg("db") = Simulation::MassTransfer::Type::FlowmapTurbulence::
          default_bubble_diameter);

  m.def(
      "set_mtr_flowmap_kla",
      [](std::shared_ptr<Api::SimulationInstance>& handle)
      {
        auto rc = handle->set_mtr(Simulation::MassTransfer::Type::FlowmapKla{});

        return static_cast<bool>(rc);
      },
      py::arg("handle"));

  m.def("set_initialiser_from_data",
        &PythonBindings::set_initialiser_from_data,
        py::arg("handle"),
        py::arg("n_species"),
        py::arg("liquid value"),
        py::arg("gas") = std::nullopt);

  m.def(
      "set_liquid_feed_linear_fed_batch",
      [](std::shared_ptr<Api::SimulationInstance>& handle,
         double flow,
         double df,
         double concentration,
         std::size_t species,
         std::size_t position)
      {
        // nullpot + false = fedbatch
        auto fd = Simulation::Feed::FeedFactory::linear(
            flow, df, concentration, species, position, std::nullopt, false);

        auto rc = handle->add_feed(fd, Phase::Liquid);

        return static_cast<bool>(rc);
      },
      py::arg("handle"),
      py::arg("flow"),
      py::arg("df"),
      py::arg("concentration_value"),
      py::arg("species"),
      py::arg("position"));

  m.def(
      "set_liquid_feed_linear",
      [](std::shared_ptr<Api::SimulationInstance>& handle,
         double flow,
         double df,
         double concentration,
         std::size_t species,
         std::size_t position)
      {
        auto fd = Simulation::Feed::FeedFactory::linear(
            flow, df, concentration, species, position, position, true);

        auto rc = handle->add_feed(fd, Phase::Liquid);

        return static_cast<bool>(rc);
      },
      py::arg("handle"),
      py::arg("flow"),
      py::arg("df"),
      py::arg("concentration_value"),
      py::arg("species"),
      py::arg("position"));

  m.def(
      "set_liquid_feed_pulse_fed_batch",
      [](std::shared_ptr<Api::SimulationInstance>& handle,
         double f_on,
         double f_off,
         double period,
         double t_on,
         double concentration,
         std::size_t species,
         std::size_t position)
      {
        // nullpot + false = fedbatch
        auto fd = Simulation::Feed::FeedFactory::pulse(f_on,
                                                       f_off,
                                                       period,
                                                       t_on,
                                                       concentration,
                                                       species,
                                                       position,
                                                       std::nullopt,
                                                       false);

        auto rc = handle->add_feed(fd, Phase::Liquid);

        return static_cast<bool>(rc);
      },
      py::arg("handle"),
      py::arg("f_on"),
      py::arg("f_off"),
      py::arg("period"),
      py::arg("t_on"),
      py::arg("concentration_value"),
      py::arg("species"),
      py::arg("position"));

  m.def(
      "set_liquid_feed_pulse",
      [](std::shared_ptr<Api::SimulationInstance>& handle,
         double f_on,
         double f_off,
         double period,
         double t_on,
         double concentration,
         std::size_t species,
         std::size_t position)
      {
        auto fd = Simulation::Feed::FeedFactory::pulse(f_on,
                                                       f_off,
                                                       period,
                                                       t_on,
                                                       concentration,
                                                       species,
                                                       position,
                                                       position,
                                                       true);

        auto rc = handle->add_feed(fd, Phase::Liquid);

        return static_cast<bool>(rc);
      },
      py::arg("handle"),
      py::arg("f_on"),
      py::arg("f_off"),
      py::arg("period"),
      py::arg("t_on"),
      py::arg("concentration_value"),
      py::arg("species"),
      py::arg("position"));
}

/**
 * @example simple_simulation.py
 *
 * This example demonstrates how to perfom a simple simulation using the python
 * API
 *
 * @code
 *   import handle_module>
 *
 *   outfolder = "./out/"
 *   simulation_name = "my_simulation_name"
 *   cma_path = "/path/to/the/cma/" #don´t forget last /
 *   def run(params):
 *       handle =
 * handle_module.init_simulation(outfolder,simulation_name,cma_path,params) #
 * cma with 500 compartment, simulation with 4 species liquid only
 *       liquid_concentration_0 = np.zeros((500,4))
 *       handle_module.set_initial_concentrations(handle,liquid_concentration_0)
 *       handle_module.register_model_name(handle, "model_name")
 *        # Apply the simulation settings
 *     rc = handle_module.apply(handle, False)
 *
 *     # Check if the simulation settings were applied successfully
 *     if not rc[0]:
 *         print(rc[1])
 *         return -1
 *
 *     # Execute the simulation
 *     rc = handle_module.exec(handle);
 *
 * @endcode
 */
