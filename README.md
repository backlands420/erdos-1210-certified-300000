# Erdős Problem #1210 — M(n) ≤ Σ_{p<n} 1/p + 1 certified for every n ≤ 300,000

For n ≥ 2 let M(n) = max Σ_{a∈A} 1/(n − a) over sets A ⊆ {1, …, n−1} of pairwise coprime integers,
H(n) = Σ_{p<n} 1/p and D(n) = M(n) − H(n). Erdős asked whether D(n) = O(1). The problem is open; **this repository does not solve it.**

Earlier finite results: the erdosproblemaday.com working report (July 2026) certified D(n) ≤ 1 for n ≤ 1000;
our verified submission 72xnjh (github.com/backlands420/erdos-1210-certified-100000) extended this to every n ≤ 100,000.

## Result (computer-assisted)

**For every integer n with 100,001 ≤ n ≤ 300,000, M(n) < Σ_{p<n} 1/p + 1.** With the earlier range this gives
D(n) ≤ 1 for all n ≤ 300,000, with equality only at n = 2, 3, 4, 6.

Both programs certify much more than D(n) < 1 on the new range:

* Largest certified upper bound for 100,000 < n ≤ 300,000: 0.840134 (reviewer program, at n = 102,684); the primary program's largest upper bound is 0.840545 (at n = 140,904).
* Largest explicit lower bound (an actual coprime set A): D(140,904) ≥ 0.839332. So max D(n) on the new range lies in [0.83933, 0.84014].
* So for 16 ≤ n ≤ 300,000 the maximum of D(n) is still D(204) = 0.969538935774… (from the report), and for n > 20,000 it is still D(24,144) = 0.889275 (from 72xnjh). No upward drift is visible.
* Sample values (upper / lower bound): D(200,000) ∈ [0.576159, 0.576159] (reviewer upper bound = primary lower bound to 10^-12), D(300,000) ∈ [0.715728, 0.715728] (same). More in `review/spot_checks.txt`.

## Method and checks

Same programs as 72xnjh, unchanged (`src/m1210.c` and `review/fast.c` are byte-identical to that repository):

1. `src/m1210.c` (primary): the report's radical-support compression M(n) = 1/(n−1) + Σ 1/(n−u_p) + P(n), only a > n/2 can give positive gain,
   and P(n) ≤ Σ y_p + Σ_S max(0, Δ(S) − y(S)) for any y ≥ 0 (Lagrangian dual; y found heuristically, then evaluated exactly).
   Fixed point 2^100 in `__int128` with outward rounding; it prints ALERT whenever its certified upper bound for D(n) is ≥ 1.
2. `review/fast.c` (written earlier by a blind referee, its own derivation, its own dual, fixed point 2^64 with outward rounding).

Over 100,001 ≤ n ≤ 300,000: **no ALERT in either program** (`results/m_*.txt`, `review/fast_100001_300000.txt`).
Every upper bound of one program is above every lower bound (explicit set) of the other at the spot checks, as it must be.

Runtime: a few CPU-hours for each program on a shared 4-core machine (not timed precisely).

## Reproduce

```
gcc -O2 -o m1210 src/m1210.c -lm ; gcc -O2 -o fast review/fast.c -lm
./m1210 100001 173205 ; ./m1210 173206 223607 ; ./m1210 223608 264575 ; ./m1210 264576 300000   # in parallel
./fast 100001 300000
grep ALERT results/*.txt review/fast_100001_300000.txt    # nothing
```

Not checked: no human has checked the runs; the compression formula is used as proved in the report (and re-proved by our referee for 72xnjh), not formalized.
Computations were done with Claude Opus (Anthropic) under the supervision of the repository owner. License: CC BY 4.0 (text), MIT (code).

## Second session (independent recheck, 25 Dec 2026)

A third Claude session on another machine checked that the four primary runs tile 100,001..300,000 with no gap and
no ALERT, that the referee run reports alerts=0, and that `src/m1210.c` and `review/fast.c` are byte-identical
(sha256) to the files in erdos-1210-certified-100000. With its own sieve for Σ_{p<n} 1/p it recomputed the lower
bound M_lo − H(n) at all 203 sampled n in the logs: every one is below the logged upper bound, which is below 1.
It did not rerun either program.
