#!/bin/bash
# Запуск и остановка экземпляра окна xrdtoolkit из рабочей копии wt_ui.
#   ./app.sh start [файл.мди]  — закрыть прежние экземпляры и открыть новый
#   ./app.sh stop
set -u
export DISPLAY=${DISPLAY:-:98}
ROOT=$(cd "$(dirname "$0")/../../.." && pwd)

stop_app() {
  for p in $(pgrep -x xrdtoolkit-qt); do
    cwd=$(readlink /proc/$p/cwd 2>/dev/null || true)
    case "$cwd" in
      */wt_ui) kill -9 "$p" 2>/dev/null ;;
    esac
  done
  sleep 1
}

case "${1:-}" in
  start)
    stop_app
    if [ $# -ge 2 ]; then
      ( cd "$ROOT" && nohup ./build/qt/xrdtoolkit-qt "$2" > /tmp/app_ui.log 2>&1 & )
    else
      ( cd "$ROOT" && nohup ./build/qt/xrdtoolkit-qt > /tmp/app_ui.log 2>&1 & )
    fi
    sleep 3
    xdotool search --name "xrdtoolkit 2.0" | tail -1
    ;;
  stop)
    stop_app
    echo "остановлено"
    ;;
  *)
    echo "использование: app.sh start [файл] | app.sh stop"
    exit 1
    ;;
esac