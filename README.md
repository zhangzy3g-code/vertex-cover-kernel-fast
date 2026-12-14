# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun competition](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/zhangzy3g-code/vertex-cover-kernel-fast/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/zhangzy3g-code/vertex-cover-kernel-fast/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of undirected graphs
(N <= 40), in pure Python. Entry for the
[make.fun competition](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).

Approach: split each graph into connected components; bipartite
components are solved by König's theorem (maximum matching), near-tree
components (average degree below 1.5) by branch-and-bound with leaf
reduction and a matching lower bound, and every other component as a
maximum clique problem on the complement graph with greedy-colouring
bounds. Two measured refinements: components with a moderate degree
spread are relabelled by ascending degree before colouring, which
tightens the bound sharply on random graphs, while near-regular
components are coloured from the highest index down. Adjacency is kept
in integer bitmasks throughout.
