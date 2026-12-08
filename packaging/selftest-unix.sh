#!/usr/bin/env bash
# Start the frozen app on macOS or Linux, let it drive itself
# (RETICORE_STUDIO_SELFTEST) and collect what happened.
set -u
mkdir -p selftest
export RETICORE_STUDIO_SELFTEST="$PWD/selftest/result.json"
if [ "$(uname)" = "Darwin" ]; then
  exe="dist/Reticore Studio.app/Contents/MacOS/ReticoreStudio"
  log="$HOME/Library/Logs/ReticoreStudio/reticore-studio.log"
else
  exe="dist/ReticoreStudio/ReticoreStudio"
  log="${XDG_STATE_HOME:-$HOME/.local/state}/ReticoreStudio/reticore-studio.log"
fi
rm -f "$log"
"$exe" --debug > selftest/stdout.txt 2>&1 &
pid=$!
for _ in $(seq 1 120); do
  kill -0 "$pid" 2>/dev/null || break
  sleep 1
done
if kill -0 "$pid" 2>/dev/null; then
  echo "App did not finish within 120 s: it hangs. Killing it."
  if [ "$(uname)" = "Darwin" ]; then screencapture -x selftest/screen.png || true; fi
  kill -9 "$pid"
fi
[ -f "$log" ] && cp "$log" selftest/ && { echo "----- log -----"; cat "$log"; }
echo "----- stdout/stderr -----"; cat selftest/stdout.txt
if [ -f selftest/result.json ]; then
  echo "----- result -----"; cat selftest/result.json
  python -c "import json,sys; sys.exit(0 if json.load(open('selftest/result.json')).get('ok') else 1)"
else
  echo "No self-test result was written."; exit 1
fi
