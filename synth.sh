#!/usr/bin/env bash
# Rebuild every input netlist in data/ from its source (about an hour; hyp and log2 take longest).
#   bash synth.sh               # uses `yosys` on your PATH
#   bash synth.sh yowasp-yosys  # or the pip build: pip3 install yowasp-yosys
# The netlists used for the report are already in data/, so you only need this to check them.
# Gate counts depend on the Yosys version; the report used Yosys 0.71.
set -eu
YOSYS="${1:-yosys}"
mkdir -p src data/epfl data/serv data/iscas89 logs

# 1. Sources
[ -d src/epfl ] || git clone --depth 1 https://github.com/lsils/benchmarks src/epfl
[ -d src/serv ] || git clone --depth 1 https://github.com/olofk/serv src/serv
if [ ! -d src/iscas ]; then
  git clone --depth 1 --filter=blob:none --sparse https://github.com/ispras/hdl-benchmarks src/iscas
  git -C src/iscas sparse-checkout set iscas89/bench
fi

# 2. EPFL: Verilog -> generic gates, flattened (one level, no hierarchy)
for f in src/epfl/arithmetic/*.v src/epfl/random_control/*.v; do
  n=$(basename "$f" .v)
  [ -s "data/epfl/$n.json.gz" ] && continue
  echo "synth $n"
  "$YOSYS" -q -l "logs/$n.log" -p "read_verilog $f; hierarchy -auto-top; synth -flatten; write_json data/epfl/$n.json"
  gzip -9 "data/epfl/$n.json"
done

# 3. SERV: optimise with the module hierarchy kept, then flatten, so every cell's name
#    still says which module it came from (the ground truth for RQ2)
if [ ! -s data/serv/serv.json.gz ]; then
  echo "synth serv"
  "$YOSYS" -q -l logs/serv.log -p "read_verilog src/serv/rtl/*.v; hierarchy -top serv_top; synth -top serv_top; flatten; write_json data/serv/serv.json"
  gzip -9 data/serv/serv.json
fi

# 4. ISCAS'89: already gate level. Skip files that are not netlists and the ".1" re-releases
#    whose original is present.
for f in src/iscas/iscas89/bench/*.bench; do
  n=$(basename "$f" .bench); base=${n%.1}
  head -c 4000 "$f" | grep -q "INPUT(" || { echo "skip $n (not a netlist)"; continue; }
  if [ "$n" != "$base" ] && [ -f "src/iscas/iscas89/bench/$base.bench" ]; then continue; fi
  cp "$f" data/iscas89/
done
echo done
