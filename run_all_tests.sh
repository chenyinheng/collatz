#!/usr/bin/env bash
# 重跑所有快速測試與證書（長時間的驗證程式只跑小參數版本）。任何失敗即停止。
set -euo pipefail
cd "$(dirname "$0")"
gcc -O3 -fopenmp -o src/verify_sieve.bin src/verify_sieve.c
gcc -O3 -fopenmp -o src/coef_sieve.bin src/coef_sieve.c
gcc -O3 -fopenmp -o src/coef_stopping.bin src/coef_stopping.c
gcc -O3 -fopenmp -o src/verify_3xm1.bin src/verify_3xm1.c
gcc -O2 -o src/cycles_3xd.bin src/cycles_3xd.c
gcc -O2 -o src/cycles_5x1.bin src/cycles_5x1.c
gcc -O2 -o src/cycles_5x1_mitm.bin src/cycles_5x1_mitm.c
gcc -O2 -frounding-math -o src/rate_Sk.bin src/rate_Sk.c -lm
run() { echo "== $*"; "$@" | tail -3; }
run python3 src/test_cyclebound.py                      # 結果 1
run python3 src/certify_cycle_bound.py                  # 結果 1, 3
run python3 src/residue_descent.py                      # 結果 2
run ./src/verify_sieve.bin 30 20                        # 結果 3（小參數）
run python3 src/backward_mod3.py                        # 結果 4
run python3 src/B_rigorous.py 301993 40                 # 結果 5
run python3 src/test_poly_lemma.py                      # 結果 6
run python3 src/test_divergence_x2p1.py                 # 結果 7
run python3 src/test_frobenius_lift.py                  # 結果 7'
run ./src/coef_stopping.bin 100000000                   # 結果 8（小參數）
run ./src/coef_sieve.bin 10825000000 30                 # 結果 9（小參數）
run python3 src/tree_lower_bound.py                     # 結果 10
run python3 src/test_tree_types.py                      # 結果 10'
run python3 src/tree_types_certify_np.py 4 44/100       # 結果 10'
run ./src/verify_3xm1.bin 30 20                         # 結果 11（小參數）
run python3 src/cyclebound_3xm1.py 40                   # 結果 11
run python3 src/test_density.py                         # 結果 12
run python3 src/test_2adic.py                           # 結果 13
run python3 src/test_classes_reach1.py                  # 結果 14
run python3 src/test_classes_2k3j.py                    # 結果 14'
run python3 src/fivex_density.py                        # 結果 15
run python3 src/fivex_limit.py                          # 結果 15′
run bash -c "./src/cycles_5x1.bin 11 2>/dev/null | sort > /tmp/c5a.txt; ./src/cycles_5x1_mitm.bin 1 11 | sort > /tmp/c5b.txt; diff /tmp/c5a.txt /tmp/c5b.txt && python3 src/verify_cycles_5x1.py /tmp/c5b.txt"   # 結果 16
run python3 src/rate_Sk.py 1000                        # 結果 17
run ./src/rate_Sk.bin 10000                             # 結果 17（應為 9483.0388797…）
run python3 src/test_cycle_lemma_Sk.py                  # 結果 17(e)
run python3 src/test_classes_prime.py                    # 結果 18
run python3 src/test_classes_all_moduli.py quick          # 結果 19（N = 7）
run python3 src/test_tree_types_a1.py                    # 結果 20
run python3 src/tree_types_a1_certify.py 6 78/100         # 結果 20（k = 6 證書）
run python3 src/test_classes_qx1.py 3                     # 結果 21（q = 3）
run python3 src/test_wieferich_qx1.py 20000             # 結果 22
run python3 src/test_composite_q_obstruction.py 300      # 結果 23(B)
run python3 src/test_class_counting.py                  # 結果 24
run python3 src/test_fivex_tree.py                      # 結果 25
run python3 src/fivex_tree_certify.py 4 38/100           # 結果 25 證書
echo "ALL TESTS PASSED"
