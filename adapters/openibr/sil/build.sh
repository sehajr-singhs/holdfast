#!/bin/sh
# Build the SIL host into adapters/openibr/sil/build/ (gitignored). Reads, never writes, the OpenIBR checkout.
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
OI=${OPENIBR:-$HOME/OpenIBR}
export PATH=/c/msys64/ucrt64/bin:$PATH
B=$HERE/build
mkdir -p $B
python "$HERE/gen_tables.py"
G=$B/guard_openibr
LIB=$OI/c_language_library
SRC="$OI/ieee_cigre_dll/gfm_battery_app.c \
 $LIB/gfm_essentials/machine_model_A/machine_model_A.c \
 $LIB/gfm_essentials/current_limiting_A/current_limiting_A.c \
 $LIB/companion_algorithms/ac_monitor_A/ac_monitor_A.c \
 $LIB/companion_algorithms/ac_checks_A/ac_checks_A.c \
 $LIB/companion_algorithms/current_source_A/current_source_A.c \
 $LIB/companion_algorithms/power_limiter_A/power_limiter_A.c \
 $LIB/design_specific_examples/circuit_controls_B/circuit_controls_B.c \
 $LIB/helper_lib/cmplx.c $LIB/helper_lib/timers.c \
 $OI/ieee_cigre_dll/test_harness/ac_network.c \
 $OI/ieee_cigre_dll/test_harness/converter_sim.c \
 $OI/ieee_cigre_dll/test_harness/inverter_requests.c"
# guard object exactly as the SIL links it (OpenIBR tables), plus the repo's own guard (generic tables) for footprint
gcc -std=c99 -O2 -Wall -c -o $B/holdfast_guard_openibr.o $G/holdfast_guard.c
gcc -std=c99 -Os -Wall -c -o $B/holdfast_guard_openibr_Os.o $G/holdfast_guard.c
gcc -std=c99 -O2 -Wall -c -o $B/holdfast_guard_repo.o $HERE/../../../guard/holdfast_guard.c
gcc -std=c99 -Os -Wall -c -o $B/holdfast_guard_repo_Os.o $HERE/../../../guard/holdfast_guard.c
gcc -std=c99 -O2 -c -o $B/sil_est.o $HERE/sil_est.c
gcc -std=c99 -O2 -Wall -I$OI/ieee_cigre_dll -I$OI -I$G -I$HERE -o $B/sil_host.exe \
  $HERE/sil_host.c $B/sil_est.o $B/holdfast_guard_openibr.o $SRC -lm
size $B/holdfast_guard_openibr.o $B/holdfast_guard_openibr_Os.o $B/holdfast_guard_repo.o $B/holdfast_guard_repo_Os.o $B/sil_est.o > $B/size.txt
cat $B/size.txt
echo built $B/sil_host.exe
