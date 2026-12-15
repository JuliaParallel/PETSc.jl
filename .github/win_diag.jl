# Throwaway: find which DLL load hangs on the Windows runner.
# Each step runs in its own Julia process and is killed after 120 s.
using Pkg

function try_step(name, code)
    println("=== ", name); flush(stdout)
    process = run(pipeline(`$(Base.julia_cmd()) --project=. -e $code`; stdout, stderr); wait = false)
    status = timedwait(() -> !process_running(process), 120)
    status === :ok || (kill(process); println("HUNG: ", name, " (killed after 120 s)"))
    status === :ok && println(name, ": exit ", process.exitcode)
end

println("TetGen_jll: ", Pkg.dependencies()[Base.UUID("b47fdcd6-d2c1-58e9-bbba-c1cee8d8c179")].version)
try_step("using PETSc_jll (loads libtet)", "using PETSc_jll; println(\"PETSc_jll loaded, libtet: \", PETSc_jll.TetGen_jll.libtet_path)")
try_step("dlopen libpetsc", "using PETSc_jll, Libdl; dlopen(PETSc_jll.libpetsc); println(\"libpetsc loaded\")")

# Same with the TetGen_jll of the last passing run
Pkg.add(name = "TetGen_jll", version = "1.6.1")
println("TetGen_jll: ", Pkg.dependencies()[Base.UUID("b47fdcd6-d2c1-58e9-bbba-c1cee8d8c179")].version)
try_step("using TetGen_jll 1.6.1", "using TetGen_jll; println(\"libtet loaded: \", TetGen_jll.libtet_path)")
try_step("dlopen libpetsc, TetGen 1.6.1", "using PETSc_jll, Libdl; dlopen(PETSc_jll.libpetsc); println(\"libpetsc loaded\")")
try_step("PETSc.initialize, TetGen 1.6.1", "using PETSc; PETSc.initialize(PETSc.petsclibs[1]); println(\"PetscInitialize returned\")")
