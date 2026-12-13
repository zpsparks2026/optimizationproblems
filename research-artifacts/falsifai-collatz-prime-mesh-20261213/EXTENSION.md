# Exact finite mesh extension (December 13, 2026 UTC)

Zach Sparks, falsIF.ai. Independently generated and replayed finite certificate, using the same attributed integral profile and proof as README.md. This is **not** an all-height record, an independently refereed result, a Lean/kernel certification, or a proof of Collatz.

The combined finite theorem is: for every integer k and positive integer m with

    50000000 <= log2(m) <= 800102993,

    |k ln(2) - m ln(3)| > m^(-405433/100000).

The previous endpoint 200037104 is included in both meshes. For the extension, regenerate from the original three sources in this directory (GNU C++17, Python 3; no external data needed):

```sh
sed 's/cap<=110000000/cap<=420000000/' finite_mesh.cpp > finite_mesh_ext.cpp
g++ -O3 -std=c++17 finite_mesh_ext.cpp -o finite_mesh_ext
./finite_mesh_ext 420000000 200037104 800000000 4054330000 680 > mesh_ext.csv 2> mesh_ext.log
sed -e 's/Q=1ULL<<36/Q=1ULL<<34/' -e 's/110000000/420000000/g' -e 's/6303309/22344479/g' -e 's/1461/2552/g' -e 's/prev=50000000/prev=200037104/' -e 's/rows==5405/rows==5168/' -e 's/prev==200037104/prev==800102993/' -e 's/margin==2800000/margin==34020000/' replay_mesh.cpp > replay_mesh_ext.cpp
g++ -O3 -std=c++17 replay_mesh_ext.cpp -o replay_mesh_ext
./replay_mesh_ext mesh_ext.csv > replay_ext.log
sed -e 's/front=50_000_000/front=200037104/' -e 's/len(rows)==5405/len(rows)==5168/' -e 's/front==200037104/front==800102993/' -e 's/mn==2800000/mn==34020000/' -e 's/front\*4\*\*4/front*4**3/' -e 's/conditional cap four/conditional cap three/' check_math.py > check_math_ext.py
python3 check_math_ext.py mesh_ext.csv > math_ext.log
```

Observed: 22,344,479 primes; 2,552 proper prime powers; 5,168 accepted mesh rows from 175,623 exact candidate checks; minimum scaled margin 34,020,000. Independent implementation with 1,000 bands and a telescoping logarithm table verified all 5,168 rows with strictly smaller natural-cost bounds. Python rational checks verified 5,168 joins and 5,167 dropped-row seam failures. Generator 23.48 s / 518,724 KiB peak RSS; replay 8.38 s / 936,808 KiB peak RSS on the local research environment. No new paid resources.

SHA-256:

    2e9ff919567181d32181eb61a84e402305d70abc4db002e12bbaeb17bab439b5  finite_mesh_ext.cpp
    9eb398fa2d7a682def6297317ea6ce48afe60cec9149b646f9f2935fe86e61ad  replay_mesh_ext.cpp
    c629e9faeb1e21ceaebe5e6b62e3e1daa1d548fbee96e0deb354adcc2fd9764d  check_math_ext.py
    8b45c2724bd94da86c14ddc171097609a1a3520a3be019fc34afbbc9871f4398  mesh_ext.csv
    93030d812aa0f95fa39c1b5bd0a18459572ca81923b946a2ab697881998d782e  replay_ext.log
    0512dc99ba4133a5927617c6ab269072057cf24aa0aa16afab6ad1f09a51c6d4  math_ext.log

Conditional research consequence only: under the inherited G091 physical-cycle entropy and high-tail hypotheses, the remaining upper-convergent height gap has at most three potentially exceptional periods, because 800102993 * 4^3 > 50914550631. These are not identified periods and this is not a proof of their exclusion. Native falsIF.ai validation of this full mathematical statement remains pending independent admission. The exact arithmetic here is local, not a native receipt.
