set -eu
cd "$(dirname "$0")/.."
# Expose internals only in temporary copies of both translation units.
tmp=$(mktemp -d)
export XDG_CACHE_HOME="$tmp" PYTHONDONTWRITEBYTECODE=1
sed 's/^private:/public:/' src/epoch_model.h > "$tmp/epoch_model.h"
cp src/epoch_model.cpp src/epoch_fast.cpp "$tmp/"
c++ -I"$tmp" -Isrc -Isrc/subprojects/treellh -Isrc/subprojects/tskit-1.0.0 -Isrc/subprojects/tskit-1.0.0/subprojects/kastore -O3 -DNDEBUG -std=c++20 -pthread -o "$tmp/ref" q_study/ref.cpp "$tmp/epoch_model.cpp" "$tmp/epoch_fast.cpp" build/lib/libtreellh.a build/lib/libtskit.a build/lib/libkastore.a -lm
MPLCONFIGDIR="$tmp" VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python q_study/study.py "$tmp"
c++ -O3 -std=c++20 q_study/gray.cpp -o "$tmp/gray"
MPLCONFIGDIR="$tmp" VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python q_study/extra.py "$tmp"
MPLCONFIGDIR="$tmp" VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python q_study/cross.py "$tmp"
c++ -O3 -std=c++20 q_study/group.cpp -o "$tmp/group"
python q_study/group.py "$tmp"
MPLCONFIGDIR="$tmp" python q_study/plot.py
python q_study/summary.py
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python q_study/reuse.py "$tmp"
