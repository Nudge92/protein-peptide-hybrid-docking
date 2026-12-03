#!/usr/bin/env bash
# HADDOCK3 실행 래퍼.
#
# 왜 래퍼가 필요한가:
# 1) 공식 docker 이미지에는 **CNS 바이너리가 없다** (라이선스 때문에 재배포 못 한다).
#    `haddock/cns/bin/x86_64-linux.bin` 자리가 비어 있어서 그대로 돌리면 도킹이 안 된다.
#    이 머신의 `~/cns_v1.3_r9` 는 macOS 용으로만 빌드돼 있었으므로 Linux 용으로 직접
#    빌드해서(external/cns_v1.3_r9) 그 자리에 **마운트**한다.
# 2) 컨테이너는 작업 디렉터리만 /data 로 본다. 설정 파일의 경로는 절대경로를 쓰면
#    컨테이너 안에서 존재하지 않는다 -> 설정은 **상대경로**로 쓰고 cwd 를 마운트한다.
#
# 사용: scripts/haddock/haddock3_run.sh <작업디렉터리> <설정파일이름>
set -euo pipefail
WORK=$(cd "$1" && pwd)
CFG="$2"
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
CNS=$(ls "$REPO"/external/cns_v1.3_r9/intel-x86_64bit-linux/source/cns_solve-*.exe 2>/dev/null | head -1)
if [ -z "${CNS:-}" ]; then
  echo "CNS 바이너리가 없다. external/cns_v1.3_r9 에서 빌드해라:" >&2
  echo "  cd external/cns_v1.3_r9 && make install CSHELL=/usr/bin/tcsh" >&2
  exit 2
fi
IMG=${HADDOCK3_IMAGE:-ghcr.io/haddocking/haddock3:latest}
CNS_IN_IMG=/usr/local/lib/python3.14/site-packages/haddock/cns/bin/x86_64-linux.bin
exec docker run --rm \
  -v "$WORK":/data -w /data \
  -v "$CNS":"$CNS_IN_IMG":ro \
  -u "$(id -u):$(id -g)" \
  "$IMG" "$CFG"
