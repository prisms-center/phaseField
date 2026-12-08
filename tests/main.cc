#include <prismspf/utilities/utilities.h>

#include <catch2/catch_session.hpp>
#include <cstdlib>

int
main(int argc, char **argv)
{
  // NOTE: We must suppress log file initialization with quiet so Catch2 can capture all
  // of stdout. Otherwise, the PRISMS-PF header will print and cause issues.
  setenv("PRISMS_PF_QUIET_MODE", "ON", 1);

  // NOTE: Always disallow threading
  prismspf::MPIInitFinalize mpi_init(argc, argv, 1);

  return Catch::Session().run(argc, argv);
}
