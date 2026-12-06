# CMake generated Testfile for 
# Source directory: /home/lilyb/school/parallel/SLURM-Speed-Apini-Parallel-Floyd-Template
# Build directory: /home/lilyb/school/parallel/SLURM-Speed-Apini-Parallel-Floyd-Template
# 
# This file includes the relevant testing commands required for 
# testing this directory and lists subdirectories to be tested as well.
include("/home/lilyb/school/parallel/SLURM-Speed-Apini-Parallel-Floyd-Template/unit_tests[1]_include.cmake")
add_test(mpi_smoke "/usr/bin/bash" "tests/mpi_smoke.sh")
set_tests_properties(mpi_smoke PROPERTIES  ENVIRONMENT "MPIRUN=/usr/bin/mpiexec" TIMEOUT "1800" WORKING_DIRECTORY "/home/lilyb/school/parallel/SLURM-Speed-Apini-Parallel-Floyd-Template" _BACKTRACE_TRIPLES "/home/lilyb/school/parallel/SLURM-Speed-Apini-Parallel-Floyd-Template/CMakeLists.txt;87;add_test;/home/lilyb/school/parallel/SLURM-Speed-Apini-Parallel-Floyd-Template/CMakeLists.txt;0;")
subdirs("googletest")
