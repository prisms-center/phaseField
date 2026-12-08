#include <deal.II/base/mpi.h>

#include <prismspf/utilities/utilities.h>

#include <catch2/catch_session.hpp>
#include <cstdlib>
#include <iostream>
#include <mpi.h>
#include <string>

namespace
{
  /**
   * Whether ctest is querying the binary for its test list (e.g. --list-tests --reporter
   * json).
   */
  bool
  is_list_query(int argc, char **argv)
  {
    for (int i = 1; i < argc; ++i)
      {
        if (std::string(argv[i]).starts_with("--list"))
          {
            return true;
          }
      }
    return false;
  }
} // namespace

int
main(int argc, char **argv)
{
  // NOTE: We must suppress log file initialization with quiet so Catch2 can capture all
  // of stdout. Otherwise, the PRISMS-PF header will print and cause issues.
  setenv("PRISMS_PF_QUIET_MODE", "ON", 1);

  // NOTE: Always disallow threading
  prismspf::MPIInitFinalize mpi_init(argc, argv, 1);

  // NOTE: If we have a list query from Catch2, only let the 0th process print to stdout.
  // All other processors should return early to avoid corrupting the json.
  if (dealii::Utilities::MPI::this_mpi_process(MPI_COMM_WORLD) != 0 &&
      is_list_query(argc, argv))
    {
      return 0;
    }

  // NOTE: Avoid duplicating console output
  if (dealii::Utilities::MPI::this_mpi_process(MPI_COMM_WORLD) != 0)
    {
      std::cout.rdbuf(NULL);
    }

  return Catch::Session().run(argc, argv);
}
