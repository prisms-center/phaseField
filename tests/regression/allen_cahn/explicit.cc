#include "../common.h"
#include <catch2/catch_approx.hpp>
#include <catch2/catch_template_test_macros.hpp>
#include <catch2/catch_test_macros.hpp>

TEMPLATE_LIST_TEST_CASE("Explicit Allen-Cahn Regression",
                        "[regression][explicit][allen_cahn]",
                        RegressionTestTypes)
{
  using namespace prismspf;

  // Grab the template parameters
  using number                  = typename TestType::real_type;
  constexpr unsigned int dim    = TestType::dim_value;
  constexpr unsigned int degree = TestType::degree_value;

  // Parameters
  constexpr number mobility           = 1.0;
  constexpr number interfacial_energy = 1.0;

  const double                 tolerance         = 1e-5;
  const std::set<unsigned int> output_increments = {2, 5, 10};

  // Define the PDE
  class ExplicitAllenCahn : public PDEOperatorBase<dim, degree, number>
  {
  public:
    using ScalarValue = dealii::VectorizedArray<number>;
    using ScalarGrad  = dealii::Tensor<1, dim, ScalarValue>;

    ExplicitAllenCahn(const UserInputParameters<dim> &_user_inputs,
                      const PhaseFieldTools<dim>     &_pf_tools)
      : PDEOperatorBase<dim, degree, number>(_user_inputs, _pf_tools) {};

    void
    set_initial_condition([[maybe_unused]] const unsigned int &index,
                          [[maybe_unused]] const unsigned int &component,
                          const dealii::Point<dim>            &point,
                          number                              &scalar_value,
                          [[maybe_unused]] number &vector_component_value) const override
    {
      const dealii::Tensor<1, dim> &mesh_size =
        this->get_user_inputs().spatial_discretization.rectangular_mesh.size;

      dealii::Point<dim> center;
      for (unsigned int direction = 0; direction < dim; ++direction)
        {
          center[direction] = 0.5 * mesh_size[direction];
        }

      constexpr number radius          = 2.0;
      constexpr number interface_width = 1.0;

      const number dist = (point - center).norm();
      scalar_value      = 0.5 * (1.0 - std::tanh((dist - radius) / interface_width));
    }

    void
    compute_rhs(FieldContainer<dim, degree, number> &variable_list,
                const SimulationTimer               &sim_timer,
                unsigned int                         solve_block_id) const override
    {
      if (solve_block_id == 0)
        {
          ScalarValue phi_val  = variable_list.template get_value<Scalar, OldOne>(0);
          ScalarGrad  phi_grad = variable_list.template get_gradient<Scalar, OldOne>(0);

          ScalarValue f_well = 4.0 * phi_val * (phi_val - 1.0) * (phi_val - 0.5);
          ScalarValue eq_phi = phi_val - sim_timer.get_timestep() * mobility * f_well;
          ScalarGrad  eqx_phi =
            -sim_timer.get_timestep() * interfacial_energy * mobility * phi_grad;

          variable_list.set_value_term(0, eq_phi);
          variable_list.set_gradient_term(0, eqx_phi);
        }
    }
  };

  // Define the fields and solve blocks
  std::vector<FieldAttributes> fields = {FieldAttributes("phi")};

  SolveBlock phi_block;
  phi_block.id            = 0;
  phi_block.solve_type    = Explicit;
  phi_block.solve_timing  = Initialized;
  phi_block.field_indices = {0};
  phi_block.dependencies_rhs =
    make_dependency_set(fields, {"old_1(phi)", "grad(old_1(phi))"});

  std::vector<SolveBlock> solve_blocks({phi_block});

  UserInputParameters<dim> user_inputs;
  user_inputs.spatial_discretization.global_refinement = 4;
  user_inputs.spatial_discretization.rectangular_mesh.size =
    make_tensor<dim, double>({10.0, 10.0, 10.0});
  user_inputs.temporal_discretization.dt           = 0.01;
  user_inputs.temporal_discretization.n_increments = *output_increments.rbegin();

  // Disable the vtu output. The regression comparison uses its own dump of the
  // solutions. Tests with post-process or nucleation rate solve blocks should instead
  // set this to output_increments, since the output increments gate those blocks.
  user_inputs.output_parameters.output_list.clear();

  PhaseFieldTools<dim>         pf_tools;
  ExplicitAllenCahn            pde_operator(user_inputs, pf_tools);
  Problem<dim, degree, number> problem(fields,
                                       solve_blocks,
                                       user_inputs,
                                       pf_tools,
                                       pde_operator);

  REQUIRE(solve(problem, output_increments, tolerance) == 0);
}
