#include <prismspf/utilities/utilities.h>

#include <catch2/catch_session.hpp>

int
main(int argc, char **argv)
{
  // NOTE: Always disallow threading
  // NOTE: Suppress log file initialization with quiet so Catch2 can capture all of
  // stdout. Otherwise, the PRISMS-PF header will print and cause issues.
  prismspf::MPIInitFinalize mpi_init(argc, argv, 1, true);

  return Catch::Session().run(argc, argv);
}
