# usage (from anywhere; paths are resolved relative to this script):
#   vivado -mode batch -source vivado/run_flow.tcl -tclargs <top> <period_ns>
#   e.g. -tclargs nlms_shift_top 100.0   (100 ns = 10 MHz operating point)
#        -tclargs nlms_sign_top  10.0    (10 ns = 100 MHz target, used for the Fmax estimate)
# Reads ../rtl/nlms_*_core.v and ../rtl/nlms_*_top.v; writes reports to vivado/reports/<top>_<period>ns/.
# Run WITHOUT an open Vivado project (project mode conflicts with read_verilog).
# The *_top wrappers leave the debug outputs unconnected so that debug-only logic is trimmed for both cores.
lassign $argv top per
set here [file dirname [file normalize [info script]]]
set rtl  [file normalize $here/../rtl]
set PART xc7a35tcpg236-1        ;# keep identical for every design that is compared
set_param general.maxThreads 3

set dir $here/reports/${top}_${per}ns
file mkdir $dir

# timing constraint: clock only, out-of-context so no I/O paths
set fh [open $dir/timing.xdc w]
puts $fh "create_clock -period $per -name clk \[get_ports clk\]"
close $fh

foreach f [concat [glob $rtl/nlms_*_core.v] [glob $rtl/nlms_*_top.v]] { read_verilog $f }
read_xdc $dir/timing.xdc
synth_design -top $top -part $PART -mode out_of_context
write_checkpoint -force $dir/post_synth.dcp
report_utilization -file $dir/util_synth.rpt

opt_design
place_design
phys_opt_design
route_design
write_checkpoint -force $dir/post_route.dcp

report_utilization    -file $dir/util_impl.rpt
report_timing_summary -file $dir/timing.rpt -delay_type min_max -max_paths 10
report_power          -file $dir/power.rpt
report_drc            -file $dir/drc.rpt
puts "DONE $top $per"
