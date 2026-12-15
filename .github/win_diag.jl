# Throwaway: find which startup call hangs on the Windows runner.
# Each step runs in its own Julia process and is killed after 120 s.
steps = [
    "MPI.Init"          => "using MPI; MPI.Init(); println(\"MPI_Init returned, rank \", MPI.Comm_rank(MPI.COMM_WORLD))",
    "dlopen libpetsc"   => "using PETSc_jll, Libdl; dlopen(PETSc_jll.libpetsc); println(\"libpetsc loaded\")",
    "PETSc.initialize"  => "using PETSc; PETSc.initialize(PETSc.petsclibs[1]); println(\"PetscInitialize returned\")",
    "init with -info"   => "using PETSc; PETSc.initialize(PETSc.petsclibs[1]; options = [\"-info\"]); println(\"PetscInitialize returned\")",
]
for (name, code) in steps
    println("=== ", name); flush(stdout)
    process = run(pipeline(`$(Base.julia_cmd()) --project=. -e $code`; stdout, stderr); wait = false)
    status = timedwait(() -> !process_running(process), 120)
    status === :ok || (kill(process); println("HUNG: ", name, " (killed after 120 s)"))
    status === :ok && println(name, ": exit ", process.exitcode)
end
