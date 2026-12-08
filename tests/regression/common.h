#pragma once

#include <deal.II/base/mpi.h>

#include <prismspf/core/problem.h>

#include <prismspf/utilities/assert.h>

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <cfloat>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <ios>
#include <limits>
#include <mpi.h>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <type_traits>
#include <vector>

#ifndef PRISMS_PF_TEST_SOURCE_DIR
#  error "PRISMS_PF_TEST_SOURCE_DIR must be defined by the build system"
#endif
#ifndef PRISMS_PF_TEST_NAME
#  error "PRISMS_PF_TEST_NAME must be defined by the build system"
#endif

static constexpr unsigned int max_increments_regression_tests = 1000;

/**
 * Problem template parameters
 */
template <unsigned int dim, unsigned int degree, typename RealType>
struct RegressionTestConfig
{
  using real_type                            = RealType;
  static constexpr unsigned int dim_value    = dim;
  static constexpr unsigned int degree_value = degree;
};

using RegressionTestTypes = std::tuple<RegressionTestConfig<2, 2, float>>;

/**
 * Set the environment variable PRISMS_PF_WRITE_REGRESSION_REFS=ON to regenerate
 * regression test references.
 */
static bool
write_references()
{
  const char *env = std::getenv("PRISMS_PF_WRITE_REGRESSION_REFS");
  return env != nullptr && std::string(env) == "ON";
}

/**
 * Name of the floating point type used in the reference file names.
 */
template <typename number>
static std::string
number_name()
{
  static_assert(std::is_same_v<number, float> || std::is_same_v<number, double>,
                "Unsupported floating point type");
  return std::is_same_v<number, float> ? "float" : "double";
}

/**
 * Reference file path
 *
 * All reference files are stored in a reference folder under the test. Each dimension,
 * degree, number, increment, and process has its own reference file.
 */
template <unsigned int dim, unsigned int degree, typename number>
static std::string
reference_file_path(unsigned int increment)
{
  ASSERT(increment <= max_increments_regression_tests,
         "Regression tests limit the number of increments. Please lower the number of "
         "increments.");

  const unsigned int num_processors =
    dealii::Utilities::MPI::n_mpi_processes(MPI_COMM_WORLD);

  const unsigned int max_increments_digits =
    std::to_string(max_increments_regression_tests).size();

  std::ostringstream file_name;
  file_name << PRISMS_PF_TEST_NAME << '.' << dim << "d.p" << degree << '.'
            << number_name<number>() << ".mpi" << num_processors << '.'
            << std::setw(max_increments_digits) << std::setfill('0') << increment
            << ".ref";

  return (std::filesystem::path(PRISMS_PF_TEST_SOURCE_DIR) / "references" /
          file_name.str())
    .string();
}

/**
 * The solutions of every field at a single increment.
 *
 * The values of all fields are concatenated into a single flat array, with
 * field_offsets[i] and field_offsets[i + 1] marking the start and end of field i.
 *
 * @note I do it this way to keep all the fields in a single file. I could simplify the
 * code by using deal.II's built-in print function, but this way provides a little extra
 * diagnostic information. Performance shouldn't matter anyway since these are meant to be
 * small tests.
 */
struct SolutionDump
{
  std::vector<std::string>  field_names;
  std::vector<unsigned int> field_offsets;
  std::vector<double>       values;
};

/**
 * Describe a flat entry of a solution dump for failure messages.
 */
static std::string
describe_entry(const SolutionDump &dump, unsigned int entry)
{
  for (unsigned int field = 0; field + 1 < dump.field_offsets.size(); ++field)
    {
      if (entry < dump.field_offsets[field + 1])
        {
          return "field " + dump.field_names[field] + " dof " +
                 std::to_string(entry - dump.field_offsets[field]);
        }
    }
  // Out of bounds
  return "entry " + std::to_string(entry);
}

/**
 * Collect the locally owned values of a solution vector from every processor in global
 * dof order.
 */
template <typename number>
static std::vector<double>
gather_solution_vector(const prismspf::SolutionVector<number> &solution)
{
  const unsigned int num_processors =
    dealii::Utilities::MPI::n_mpi_processes(MPI_COMM_WORLD);

  // Local values first
  std::vector<double> local_values(solution.locally_owned_size());
  for (unsigned int index = 0; index < local_values.size(); ++index)
    {
      local_values[index] = (double) solution.local_element(index);
    }

  // Determine how much each processor contributes and where it lands
  const int        local_size = local_values.size();
  std::vector<int> sizes(num_processors, 0);
  MPI_Allgather(&local_size, 1, MPI_INT, sizes.data(), 1, MPI_INT, MPI_COMM_WORLD);

  std::vector<int> offsets(num_processors, 0);
  for (unsigned int processor = 1; processor < num_processors; ++processor)
    {
      offsets[processor] = offsets[processor - 1] + sizes[processor - 1];
    }

  // NOTE: We are assuming that processors hold data sequentially. Aka, the 1st process
  // holds 0-9, the 2nd 10-19, and so on.
  std::vector<double> global_values(offsets.back() + sizes.back());
  MPI_Allgatherv(local_values.data(),
                 local_size,
                 MPI_DOUBLE,
                 global_values.data(),
                 sizes.data(),
                 offsets.data(),
                 MPI_DOUBLE,
                 MPI_COMM_WORLD);

  return global_values;
}

/**
 * Convert solutions to a usable format.
 */
template <unsigned int dim, typename number>
static SolutionDump
dump_solutions(const std::vector<prismspf::FieldAttributes> &field_attributes,
               const prismspf::SolutionIndexer<dim, number> &solution_indexer,
               [[maybe_unused]] unsigned int                 increment)
{
  SolutionDump dump;

  for (unsigned int index = 0; index < field_attributes.size(); ++index)
    {
      const std::vector<double> field_values =
        gather_solution_vector<number>(solution_indexer.get_solution_vector(index));

      dump.field_names.push_back(field_attributes[index].name);
      dump.field_offsets.push_back((unsigned int) dump.values.size());
      dump.values.insert(dump.values.end(), field_values.begin(), field_values.end());
    }
  dump.field_offsets.push_back((unsigned int) dump.values.size());

  return dump;
}

/**
 * Write a solution dump to the reference file of the given increment.
 */
template <unsigned int dim, unsigned int degree, typename number>
static void
write_reference(const SolutionDump &dump, unsigned int increment)
{
  // Only write on 0th process
  if (dealii::Utilities::MPI::this_mpi_process(MPI_COMM_WORLD) != 0)
    {
      return;
    }

  const std::filesystem::path path = reference_file_path<dim, degree, number>(increment);
  std::filesystem::create_directories(path.parent_path());

  std::ofstream output(path);
  INFO("Reference file " << path.string());
  REQUIRE(output.is_open());

  output << "# PRISMS-PF regression reference\n";
  output << "# increment " << increment << '\n';
  output << "# processors " << dealii::Utilities::MPI::n_mpi_processes(MPI_COMM_WORLD)
         << '\n';
  output << std::scientific
         << std::setprecision(std::numeric_limits<number>::max_digits10);

  for (unsigned int field = 0; field < dump.field_names.size(); ++field)
    {
      const unsigned int begin = dump.field_offsets[field];
      const unsigned int end   = dump.field_offsets[field + 1];

      output << "# field " << field << ' ' << dump.field_names[field] << ' '
             << (end - begin) << '\n';
      for (unsigned int entry = begin; entry < end; ++entry)
        {
          output << dump.values[entry] << ' ';
        }
    }
}

/**
 * Read a previously written reference file.
 */
static SolutionDump
read_reference(const std::string &path)
{
  std::ifstream input(path);
  INFO("Reference file " << path
                         << " (regenerate with PRISMS_PF_WRITE_REGRESSION_REFS=ON)");
  REQUIRE(input.is_open());

  SolutionDump dump;

  std::string line;
  while (std::getline(input, line))
    {
      if (line.empty())
        {
          continue;
        }
      if (line.front() == '#')
        {
          std::istringstream header(line);
          std::string        hash;
          std::string        keyword;
          header >> hash >> keyword;
          if (keyword == "field")
            {
              unsigned int field = 0;
              std::string  name;
              header >> field >> name;
              dump.field_names.push_back(name);
              dump.field_offsets.push_back((unsigned int) dump.values.size());
            }
          continue;
        }

      std::istringstream iss(line);
      double             value = -DBL_MAX;
      while (iss >> value)
        {
          dump.values.push_back(value);
        }
    }
  dump.field_offsets.push_back((unsigned int) dump.values.size());

  return dump;
}

/**
 * Compare a solution dump against the reference file of the given increment.
 */
template <unsigned int dim, unsigned int degree, typename number>
static void
compare_to_reference(const SolutionDump &dump, unsigned int increment, double tolerance)
{
  const std::string  path      = reference_file_path<dim, degree, number>(increment);
  const SolutionDump reference = read_reference(path);

  INFO("Increment " << increment << " reference file " << path);
  REQUIRE(reference.field_names == dump.field_names);
  REQUIRE(reference.values.size() == dump.values.size());

  // Find the largest deviation so that a failure points at a single entry
  unsigned int worst_entry     = 0;
  double       worst_deviation = 0.0;
  for (unsigned int entry = 0; entry < dump.values.size(); ++entry)
    {
      const double deviation = std::abs(dump.values[entry] - reference.values[entry]) /
                               std::max(1.0, std::abs(reference.values[entry]));
      if (deviation > worst_deviation)
        {
          worst_deviation = deviation;
          worst_entry     = entry;
        }
    }

  INFO("Largest deviation at " << describe_entry(dump, worst_entry) << ": computed "
                               << dump.values[worst_entry] << " reference "
                               << reference.values[worst_entry]);
  REQUIRE(worst_deviation <= tolerance);
}

/**
 * Solve a problem with a set of increments to dump.
 */
template <unsigned int dim, unsigned int degree, typename number>
static int
solve(prismspf::Problem<dim, degree, number> &problem,
      const std::set<unsigned int>           &output_increments,
      double tolerance = 10.0 * std::numeric_limits<number>::epsilon())
{
  using namespace prismspf;

  int exit_status = 0;
  {
    const UserInputParameters<dim> &user_inputs =
      problem.get_solve_context().get_user_inputs();
    const TemporalDiscretization &time_info = user_inputs.temporal_discretization;
    SimulationTimer &sim_timer = problem.get_solve_context().get_simulation_timer();

    ASSERT(user_inputs.temporal_discretization.n_increments <=
             max_increments_regression_tests,
           "Regression tests limit the number of increments. Please lower the number of "
           "increments.");

    problem.init_system();

    const std::vector<FieldAttributes> &field_attributes =
      problem.get_solve_context().get_field_attributes();
    const SolutionIndexer<dim, number> &solution_indexer =
      problem.get_solve_context().get_solution_indexer();

    sim_timer.set_increment(time_info.initial_increment);
    sim_timer.set_time(time_info.initial_time);
    while (sim_timer.get_increment() <= time_info.n_increments && exit_status == 0)
      {
        exit_status = problem.solve_increment(sim_timer);

        const unsigned int increment = sim_timer.get_increment();
        if (exit_status == 0 && output_increments.contains(increment))
          {
            const SolutionDump dump =
              dump_solutions(field_attributes, solution_indexer, increment);

            if (write_references())
              {
                write_reference<dim, degree, number>(dump, increment);
              }
            else
              {
                compare_to_reference<dim, degree, number>(dump, increment, tolerance);
              }
          }

        sim_timer.increment();
      }
  }

  return exit_status;
}
