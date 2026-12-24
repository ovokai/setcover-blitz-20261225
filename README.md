# Set Cover Blitz: Minimum Subsets in Least CPU

[![competition](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/ovokai/setcover-blitz-20261225/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/ovokai/setcover-blitz-20261225/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

Exact minimum set cover solver in pure-stdlib Python. Reductions
(dominated sets/elements, essential elements), greedy upper bound, then
iterative-deepening DFS branching on the least-covered element with
packing/capacity lower bounds, a minimum-gain candidate filter, and
memoised failures. Reads the grader file in `/input` and writes
`/output`; also accepts the batch on stdin.
