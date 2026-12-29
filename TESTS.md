# Test record

Clean-copy test, 2026-12-29: package copied to a fresh directory and

  sh run_tests.sh 16000000000000000 16000000150089698 200000000

run under `nice -n 10`. Result: ALL TESTS PASS (71 s wall under load).

- Self-test: Baillie-PSW vs Sinclair Miller-Rabin, 200,000 random values
  below 10^17 plus known pseudoprimes: PASS.
- Tau bound: max tau(n) = 64,512 for n < 10^17 (tau_max.py).
- Anchor N=10^10: frontier 19, merge at N+6,200,970 (Szczupak).
- Anchor N=10^12: frontier 27, merge at 1,000,030,000,878, solver and
  independent verifier agree (2,851,970 steps).
- Negative control 1: tampered expected merge rejected.
- Negative control 2: truncated height cap does not claim success.
- Negative control 3: solver truncated cap reports not merged.
- Main claim: independent verifier PASS at N=1.6x10^16, final merge
  16,000,000,150,089,698, 10,806,218 steps; frontier list, merge events
  and step count identical between solver.c and verifier.c.
- Checkpoint/resume identity verified separately at N=10^12 (run to
  height 10^7, resumed to merge, same final merge value).
