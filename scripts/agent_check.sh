#!/bin/bash
# Runs Onca's checks safely for agents (run it inside WSL2):
#   bash scripts/agent_check.sh tests <test paths...>   more than six files: six groups at once
#   bash scripts/agent_check.sh lint
#   bash scripts/agent_check.sh full        every offline test, six groups side by side, then lint
# A dummy API key and a dead address mean no paid model call is possible, and ONCA_DATA_DIR is
# a new throwaway folder. Tests marked r, reference or llm are never run.
# Pytest options are refused: they could select those tests, or run none and still pass.
# Exit code: 0 only when everything asked for passed and at least one test ran.
set -u
PARTS=6
MARKS="not r and not reference and not llm"

usage() { sed -n '2,9p' "$0" | sed 's/^# \{0,1\}//'; exit 2; }
mode="${1:-}"; [ $# -gt 0 ] && shift
case "$mode" in
  tests) [ $# -gt 0 ] || usage ;;
  lint|full) [ $# -eq 0 ] || usage ;;
  *) usage ;;
esac

root="$(cd "$(dirname "$0")/.." && pwd)"
cd "$root" || exit 1
for arg in "$@"; do
  case "$arg" in -*) echo "agent_check: options are not allowed: $arg"; exit 2 ;; esac
  [ -e "${arg%%::*}" ] || { echo "agent_check: no such path: $arg"; exit 2; }
done
export PATH="$HOME/.pixi/bin:$PATH"
hook="$(pixi shell-hook --frozen --no-install --manifest-path "$root/pixi.toml")" || exit 1
eval "$hook"
cd "$root" || exit 1

mkdir -p /var/tmp/onca-agents          # on disk: /tmp is memory and fills up
work="$(mktemp -d /var/tmp/onca-agents/run.XXXXXX)" || exit 1
trap 'rm -rf "$work"' EXIT
export ANTHROPIC_API_KEY=dummy ANTHROPIC_BASE_URL=http://127.0.0.1:9
export TMPDIR="$work" ONCA_DATA_DIR="$work/data" PYTHONPATH="$root/src" PYTHONDONTWRITEBYTECODE=1
unset PYTEST_ADDOPTS

run_pytest() {  # <name> <paths...>
  local name="$1"; shift
  mkdir -p "$work/$name-data"
  ONCA_DATA_DIR="$work/$name-data" python -m pytest -q -rs -p no:cacheprovider \
    --basetemp="$work/$name-tmp" -m "$MARKS" "$@"
}

run_lint() {
  local bad=0
  ruff check src tests scripts || bad=1
  ruff format --check src tests scripts || bad=1
  mypy src || bad=1
  return $bad
}

run_groups() {  # <paths...>
  local files=() group=() pids=() bad=0 ran=0 code i j
  # Whole files only, largest first, dealt out in turn.
  mapfile -t files < <(find "$@" -name 'test_*.py' -printf '%s %p\n' | sort -rn | cut -d' ' -f2-)
  for ((i = 0; i < PARTS; i++)); do
    group=()
    for ((j = i; j < ${#files[@]}; j += PARTS)); do group+=("${files[j]}"); done
    # In path order: files of one folder kept together, or pytest loses that folder's conftest.py.
    mapfile -t group < <(printf '%s\n' "${group[@]}" | sort)
    run_pytest "part$i" "${group[@]}" > "$work/part$i.log" 2>&1 &
    pids+=($!)
  done
  echo "test files: ${#files[@]}"
  for ((i = 0; i < PARTS; i++)); do
    wait "${pids[i]}"; code=$?
    if [ "$code" -eq 0 ] || [ "$code" -eq 5 ]; then  # 5: every test in the group was deselected
      [ "$code" -eq 0 ] && ran=1
      grep '^SKIPPED' "$work/part$i.log"
      echo "part $i: $(tail -1 "$work/part$i.log")"
    else
      bad=1
      echo "part $i FAILED:"
      tail -60 "$work/part$i.log"
    fi
  done
  [ "$bad" -eq 1 ] || [ "$ran" -eq 1 ] || { echo "no tests ran"; bad=1; }
  return $bad
}

run_tests() {  # <paths...>: side by side when there are many files, else in one go
  local arg
  for arg in "$@"; do case "$arg" in *::*) run_pytest tests "$@"; return ;; esac; done
  if [ "$(find "$@" -name 'test_*.py' | wc -l)" -gt "$PARTS" ]; then
    run_groups "$@"
  else
    run_pytest tests "$@"
  fi
}

status=0
case "$mode" in
  tests) run_tests "$@" || status=1 ;;
  lint) run_lint || status=1 ;;
  full) run_groups tests || status=1; run_lint || status=1 ;;
esac
[ "$status" -eq 0 ] && echo "agent_check $mode: PASSED" || echo "agent_check $mode: FAILED"
exit "$status"
