while pgrep -f "scan.py r" >/dev/null; do sleep 3; done
for m in k d o; do nice -n 10 ${PY:-python} -W ignore scan.py $m > scan_$m.log 2>&1; done
