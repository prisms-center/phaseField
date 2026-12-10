// SPDX-FileCopyrightText: © 2026 PRISMS Center at the University of Michigan
// SPDX-License-Identifier: GNU Lesser General Public Version 2.1

#pragma once

#include <prismspf/core/field_attributes.h>
#include <prismspf/core/refinement_manager.h>
#include <prismspf/core/simulation_timer.h>
#include <prismspf/core/types.h>

#include <prismspf/nucleation/nucleation_manager.h>
#include <prismspf/nucleation/nucleus_refinement_function.h>

#include <prismspf/solvers/solve_context.h>

#include <prismspf/utilities/integrator.h>
#include <prismspf/utilities/logger.h>

#include <prismspf/config.h>

PRISMS_PF_BEGIN_NAMESPACE

/**
 * @brief This is the main class that handles the construction and solving of
 * user-specified PDEs.
 */
template <unsigned int dim, unsigned int degree, typename number>
class Problem
{
public:
  /**
   * @brief Constructor.
   */
  Problem(const std::vector<FieldAttributes>   &field_attributes,
          const std::vector<SolveBlock>        &solve_blocks,
          const UserInputParameters<dim>       &_user_inputs,
          PhaseFieldTools<dim>                 &_pf_tools,
          PDEOperatorBase<dim, degree, number> &_pde_operator);

  /**
   * @brief Main time-stepping loop that calls solve_increment, init_system,
   * output_results, etc...
   */
  void
  solve();

  /**
   * @brief Solve a single increment of the given PDEs. Returns nonzero if any exit_early
   * condition is raised.
   */
  int
  solve_increment(SimulationTimer &sim_timer);

  /**
   * @brief Initialize the system.
   */
  void
  init_system();

  /**
   * @brief Load initial conditions from files and distribute the values
   */
  void
  read_all_ic_files();

  /**
   * @brief Get the solve context object.
   */
  const SolveContext<dim, degree, number> &
  get_solve_context() const;

  /**
   * @brief Get the solve context object.
   */
  SolveContext<dim, degree, number> &
  get_solve_context();

private:
  /**
   * @brief Field attributes.
   */
  std::vector<FieldAttributes> field_attributes;

  /**
   * @brief Solve groups.
   */
  std::vector<SolveBlock> solve_blocks;

  /**
   * @brief User-inputs.
   */
  const UserInputParameters<dim> *user_inputs_ptr;

  /**
   * @brief Phase field tools.
   */
  PhaseFieldTools<dim> *pf_tools;

  /**
   * @brief Triangulation handler.
   */
  TriangulationManager<dim> triangulation_manager;

  /**
   * @brief DoF manager.
   */
  DoFManager<dim, degree> dof_manager;

  /**
   * @brief Constraint handler.
   */
  ConstraintManager<dim, degree, number> constraint_manager;

  /**
   * @brief Solve context.
   */
  SolveContext<dim, degree, number> solve_context;

  /**
   * @brief Solvers.
   */
  std::vector<std::shared_ptr<SolverBase<dim, degree, number>>> solvers;

  /**
   * @brief Solution indexer
   */
  SolutionIndexer<dim, number> solution_indexer;

  /**
   * @brief Grid refiner.
   */
  RefinementManager<dim, degree, number> grid_refiner;
};

PRISMS_PF_END_NAMESPACE
