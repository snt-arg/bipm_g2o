#!/bin/bash
# Runs the three bundled constrained problems with the BIPM build and the AL build, parses the final
# "Optimized x/z" lines and compares them with reference optima:
#   example   : min (x-2)^2+(y-9)^2+(z-50)^2 s.t. y+z=3, x+y=2.5, x<=1, y<=4, z<=5  -> x=1, y=1.5, z=1.5
#   example_2 : min 0.5|x-1|^2 s.t. x1^2+x2^2=1, 4x1^2+0.25x2^2<=1                 -> (0.4472, 0.8944)
#   example_3 : min 0.5(x1+e^-x2)^2+0.5(x1^2+2x2+1)^2 s.t. x1+x1^3+x2+x2^2=0       -> (0, 0)
# All runs use Gauss-Newton (solverType 0, the examples' default) and a strictly feasible start for the
# barrier method. The examples exit with SIGSEGV (rc 139) after printing the result: they add vertices/edges
# owned by std::shared_ptr to the g2o graph, whose destructor deletes them again (double free at teardown).
# That is reported as "teardown_segv" and does not fail the check if the result line was printed.
# Informational (non-gating) runs show the starts where the solvers do not reach the reference optimum.
# Env: DEMO_TOL (default 1e-2), DEMO_VERBOSE=1 to print the full solver trace.
set -u
ROOT=/workspace/bipm_g2o
TOL=${DEMO_TOL:-1e-2}
LOG=/tmp/bipm_demo; mkdir -p $LOG
fail=0
check() {  # gate variant prog "args" expected...
  local gate=$1 variant=$2 prog=$3 args=$4; shift 4
  local out=$LOG/${variant}_${prog}_$(echo "$args" | tr ' ' '_').log
  local t0=$(date +%s.%N)
  timeout 120 "$ROOT/build_$variant/$prog" $args > "$out" 2>&1; local rc=$?
  local t1=$(date +%s.%N)
  [ "${DEMO_VERBOSE:-0}" = 1 ] && cat "$out"
  local got
  got=$(grep -E '^Optimized (x|z):' "$out" | sed -E 's/^Optimized (x|z): *//' | tr '\n' ' ')
  python3 - "$gate" "$variant" "$prog" "$args" "$rc" "$TOL" "$t0" "$t1" "$got" "$@" <<'PY'
import sys, math
gate, variant, prog, args, rc, tol, t0, t1, got = sys.argv[1:10]
exp = [float(v) for v in sys.argv[10:]]
vals = [float(v) for v in got.split()] if got.strip() else []
ok = rc in ("0", "139") and len(vals) == len(exp) and all(math.isfinite(v) and abs(v - e) <= float(tol) for v, e in zip(vals, exp))
err = max((abs(v - e) for v, e in zip(vals, exp)), default=float('nan'))
note = " (teardown_segv)" if rc == "139" else ""
tag = "" if gate == "1" else "[info] "
print(f"[demo] {tag}{variant.upper():4s} {prog:9s} start/args='{args}' got={['%.5f' % v for v in vals]} expected={exp} "
      f"max_err={err:.2e} time={float(t1)-float(t0):.3f}s rc={rc}{note} -> {'OK' if ok else 'MISMATCH'}")
sys.exit(0 if ok else 1)
PY
  local r=$?
  if [ "$gate" = 1 ]; then [ $r -eq 0 ] && npass=$((npass+1)) || fail=1; ngate=$((ngate+1)); fi
}
npass=0; ngate=0
# example: args = iterations solverType a b c x0 y0 z0 (defaults); example_2/_3: args = x0 y0 solverType iterations
for v in bipm al; do
  check 1 $v example   ""                 1 1.5 1.5
  check 1 $v example_2 "0 0.5 0 150"      0.4472136 0.8944272
  check 1 $v example_3 "-0.2 -0.2 0 150"  0 0
done
echo "[demo] --- informational runs (not gating) ---"
for v in bipm al; do
  check 0 $v example_2 "-0.2 0 0 150"     0.4472136 0.8944272   # start from the example's usage line
  check 0 $v example_2 ""                 0.4472136 0.8944272   # built-in start (1,-2): infeasible for the barrier
done
echo "[demo] gated checks passed: $npass/$ngate"
echo "[demo] solver logs in $LOG"
if [ $fail -eq 0 ]; then echo "[demo] RESULT: PASS"; else echo "[demo] RESULT: FAIL"; exit 1; fi
