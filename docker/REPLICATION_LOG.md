---
venue: RAL
year: 2025
repo: snt-arg__bipm_g2o
url: https://github.com/snt-arg/bipm_g2o
commit: 5909c41
paper: Barrier Method for Inequality Constrained Factor Graph Optimization With Application to Model Predictive Control
languages: C++
ros: none
upstream_docker: Dockerfile broken (unpinned g2o master no longer finds CHOLMOD on Ubuntu 22.04, so g2o::solver_cholmod is missing and the project fails at CMake)
replication_files: docker/Dockerfile.demo, docker/run_demo.sh
base_image: ubuntu:24.04
gpu_required: "no"
data: none
demo: builds the header-only BIPM and AL g2o extensions against pinned g2o and solves the 3 bundled constrained problems with both solvers, checking the optima
run_command: docker build -t osrr/snt-arg__bipm_g2o:demo -f docker/Dockerfile.demo . && docker run --rm -e NVIDIA_VISIBLE_DEVICES=void osrr/snt-arg__bipm_g2o:demo
result: partial
result_detail: 6/6 gated checks OK (BIPM and AL reach the reference optima of the 3 toy problems, max err 7e-5); the paper's ACC MPC application is not in the repo; BIPM stalls on example_2 from its documented start; all examples segfault at exit (double free)
fixes: Ubuntu 24.04 (SuiteSparse 7 CMake configs) instead of 22.04; g2o pinned to 502c4077 (2026-03-14) instead of master; README patch (virtual SparseOptimizer::update) applied with a check; build both -DUSE_BIPM=ON/OFF; feasible start for example_2; tolerate the exit-time SIGSEGV after the result line
image_size: 656 MB
build_minutes: 3
work_minutes: 15
date: "2026-12-12"
---

## Summary

bipm_g2o is a header-only C++ extension of g2o adding equality/inequality constraint edges solved by a Barrier
Interior Point Method (and an Augmented Lagrangian baseline). The upstream Dockerfile no longer produces a
working build. A replication image (Ubuntu 24.04, g2o pinned to the March 2026 master, the README's one-line g2o
patch) builds the library and all three bundled examples for both solvers. The demo solves the three
constrained toy problems and matches the analytic / SLSQP optima (6/6 checks). The result is **partial** because
the paper's showcase (adaptive cruise control MPC, convergence and timing comparisons) is not in the repository.
Also, the examples crash at exit (double free), and BIPM does not converge on example_2 from the start given in that example's usage line.

## Repository

- `include/bipm_g2o/`: `SparseOptimizerBIPM`, `SparseOptimizerAL`, constraint edge base classes, Lagrange
  multiplier vertex, Eigen LU/QR linear solvers.
- `example/example{,_2,_3}.cpp`: a QP with 2 equalities and 3 bounds; a circle equality plus an ellipse inequality;
  a nonlinear equality-only problem. `-DUSE_BIPM=ON/OFF` selects the solver at compile time.
- `docker/Dockerfile` + `docker/startup.sh` (upstream): Ubuntu 22.04, g2o master cloned and patched, entrypoint
  re-clones bipm_g2o from GitHub and opens an interactive shell.
- No ROS, no GPU, no data.

## Steps

1. Built the upstream `docker/Dockerfile` (g2o master = `fd656273`, 2026-09-26). The image built in about 3 minutes. Building the
   project inside it failed:
   ```
   CMake Error at CMakeLists.txt:54 (add_executable):
     Target "example" links to target "g2o::solver_cholmod" but the target was not found.
   ```
   The g2o configure step printed `Could not find a package configuration file provided by "CHOLMOD"` and then
   `Disable support for Cholmod`. g2o commit 2f0720e5 (Oct 2025, "Drop custom script for finding
   SuiteSparse") removed its own FindCHOLMOD, and Ubuntu 22.04's SuiteSparse 5.10 has no CMake config. So the
   upstream Dockerfile was already broken when the repo was published in March 2026.
2. Wrote `docker/Dockerfile.demo`. It uses Ubuntu 24.04, whose SuiteSparse 7.6 ships `CHOLMODConfig.cmake`. g2o is pinned to
   `502c4077`, the last master commit before this repo's last commit (2026-03-27). The `virtual update` patch is
   applied with sed and checked with grep. Apps, examples and OpenGL are not built. The local checkout is built
   twice (`build_bipm`, `build_al`). Build time is 2.6 min and the image is 656 MB.
3. First demo run: every binary printed its `Optimized x:` line and then died with SIGSEGV (rc 139). The cause is
   in the examples: vertices and edges are `std::shared_ptr`/raw `new` and are added by raw pointer, and
   g2o's `HyperGraph::clear()` deletes them again in the optimizer destructor (a double free at teardown). The
   demo accepts rc 139 only when the result line was printed, and reports it as `teardown_segv`.
4. example_2 with BIPM from its built-in start `(1,-2)` does not move, because that start is infeasible for
   `4x1^2+0.25x2^2<=1` and a barrier method needs a strictly feasible start. From `(-0.2, 0)`, the start in the
   example's usage line, it stalls at `(-0.474, 0.633)`, which violates the equality. I swept a few starts
   with GN/LM/Dogleg. From feasible starts with x1 >= 0, such as `(0,0.5)`, `(0.2,0.5)`, `(0.3,0.9)` and `(0.1,1.5)`, GN
   always converges to `(0.44721, 0.89444)`. LM and Dogleg often stop elsewhere. The gated demo uses GN from `(0, 0.5)`, and the
   failing starts are kept as informational runs. AL solves example_2 from `(-0.2,0)`. From `(1,-2)` it
   reaches the other feasible KKT point `(0.447,-0.894)`.
5. Reference optima: example 1 is analytic `(1,1.5,1.5)` (stated in the source). example_2 is `(1/sqrt5, 2/sqrt5)`
   (the inequality is active, both constraints intersect). example_3 is `(0,0)` (SLSQP from several starts).

## Result

```
[demo] BIPM example   start/args='' got=['1.00000', '1.50000', '1.50000'] expected=[1.0, 1.5, 1.5] max_err=0.00e+00 time=0.074s rc=139 (teardown_segv) -> OK
[demo] BIPM example_2 start/args='0 0.5 0 150' got=['0.44721', '0.89443'] expected=[0.4472136, 0.8944272] max_err=3.60e-06 time=0.080s rc=139 (teardown_segv) -> OK
[demo] BIPM example_3 start/args='-0.2 -0.2 0 150' got=['0.00000', '-0.00000'] expected=[0.0, 0.0] max_err=8.33e-07 time=0.079s rc=139 (teardown_segv) -> OK
[demo] AL   example   start/args='' got=['1.00003', '1.49995', '1.50007'] expected=[1.0, 1.5, 1.5] max_err=7.00e-05 time=0.073s rc=139 (teardown_segv) -> OK
[demo] AL   example_2 start/args='0 0.5 0 150' got=['0.44721', '0.89443'] expected=[0.4472136, 0.8944272] max_err=6.00e-07 time=0.074s rc=139 (teardown_segv) -> OK
[demo] AL   example_3 start/args='-0.2 -0.2 0 150' got=['0.00001', '-0.00001'] expected=[0.0, 0.0] max_err=6.92e-06 time=0.074s rc=139 (teardown_segv) -> OK
[demo] --- informational runs (not gating) ---
[demo] [info] BIPM example_2 start/args='-0.2 0 0 150' got=['-0.47431', '0.63278'] expected=[0.4472136, 0.8944272] max_err=9.22e-01 ... -> MISMATCH
[demo] [info] BIPM example_2 start/args='' got=['1.00000', '-2.00000'] expected=[0.4472136, 0.8944272] max_err=2.89e+00 ... -> MISMATCH
[demo] [info] AL   example_2 start/args='-0.2 0 0 150' got=['0.44721', '0.89443'] expected=[0.4472136, 0.8944272] max_err=6.00e-07 ... -> OK
[demo] [info] AL   example_2 start/args='' got=['0.44721', '-0.89445'] expected=[0.4472136, 0.8944272] max_err=1.79e+00 ... -> MISMATCH
[demo] gated checks passed: 6/6
[demo] RESULT: PASS
```

The BIPM solution of example 1 is exact to the printed precision. The AL solution is about 1e-4 off (tolerance
1e-3), which is consistent with the paper's claim that BIPM is more accurate than AL.

## How to reproduce

```bash
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/snt-arg__bipm_g2o.git
cd snt-arg__bipm_g2o
docker build -t osrr/snt-arg__bipm_g2o:demo -f docker/Dockerfile.demo .
docker run --rm --name osrr_bipm -e NVIDIA_VISIBLE_DEVICES=void osrr/snt-arg__bipm_g2o:demo
# full solver traces:
docker run --rm -e DEMO_VERBOSE=1 -e NVIDIA_VISIBLE_DEVICES=void osrr/snt-arg__bipm_g2o:demo
# single run, e.g. BIPM example_2 from (0, 0.5), Gauss-Newton, 150 iterations:
docker run --rm -e NVIDIA_VISIBLE_DEVICES=void osrr/snt-arg__bipm_g2o:demo \
    /workspace/bipm_g2o/build_bipm/example_2 0 0.5 0 150
```

## Limitations / notes

- The paper's application, constrained MPC for adaptive cruise control, and its BIPM-vs-AL convergence and timing
  comparisons are not in the repository, despite the README's "Application: Adaptive Cruise Control" section.
  Only the three toy problems can be run.
- All examples crash at exit (double free between `shared_ptr`-owned graph elements and g2o's
  `HyperGraph::clear()`). The results are printed before the crash. A possible upstream fix is to allocate them with plain `new`
  and let the optimizer own them.
- `CMakeLists.txt` sets `USE_BIPM` OFF by default, although the README says BIPM is the default.
- The example usage lines do not match the argument parsing. For example, `./example 0 150 ...` is parsed as 0 iterations.
- The upstream Dockerfile depends on unpinned g2o master. It can be fixed by moving to Ubuntu 24.04 or by pinning
  g2o before 2f0720e5.
- CPU only; no GPU path is needed. Each solve takes less than 0.1 s.
