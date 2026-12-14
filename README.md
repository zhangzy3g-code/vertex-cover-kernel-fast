# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun competition](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/zhangzy3g-code/vertex-cover-kernel-fast/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/zhangzy3g-code/vertex-cover-kernel-fast/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of undirected graphs
(N <= 40), in pure Python. Entry for the
[make.fun competition](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).

Approach: split each graph into connected components; bipartite
components are solved by König's theorem (maximum matching), sparse
components by branch-and-bound with leaf reduction and a matching
lower bound, and denser components as a maximum clique problem on the
complement graph with greedy-colouring bounds. Adjacency is kept in
integer bitmasks throughout.
