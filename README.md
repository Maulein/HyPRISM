# HyPRISM
A shared-memory parallel algorithm for constructing minimally connected spanning subhypergraphs

Copyright (c) 2026 Maulein Pathak
This code is part of the work titled “HyPRISM for finding minimally connected spanning subhypergraphs". It is adapted from the work done under the following projects :
“Practical Parallel Hypergraph Algorithms (PPoPP 2020 Artifact Evaluation”, 
proceedings of the ACM SIGPLAN Symposium on Principles and Practice of Parallel Programming (PPoPP) 2020
Hygra:Parallel hypergraph processing framework - https://github.com/jshun/ppopp20-ae
Copyright (c) 2014 Julian shun
	MIT License
 "Theoretically Efficient Parallel Graph Algorithms Can Be Fast and Scalable", presented at Symposium on Parallelism in Algorithms and Architectures, 2018. 
GBBS: Graph Based Benchmark Suite - https://github.com/ParAlg/gbbs
Copyright (c) 2018 Laxman Dhulipala, Guy Blelloch, and Julian Shun
MIT License

***Organization***
The repository contains code files for our work titled “HyPRISM for finding minimally connected spanning subhypergraphs". 
Our work includes implementations of parallel shared-memory hypergraph algorithms for producing minimally connected spanning sub-hypergraphs under the variants: EP-BHP, HyPRISM-SeqTest-Only and HyPRISM. 

***Compiling and Running Code*** 
*Refer to https://github.com/jshun/ligra/blob/master/README.md to bring up the Hygra Framework; and compile and run the hypergraph applications.
*Invoke the communityToHyperAdj hypergraph converter to transform a community network in SNAP format (tab-separated communities) into a symmetric adjacency hypergraph format. For hypergraphs from the ARB dataset collection (comma-separated hyperedges), the same converter can be applied after replacing commas with tabs.
*Add file HyperHyPRISM.C to apps/hyper directory and append the corresponding target to the Makefile. Replace vertexSubset.h. 
  EP-BHP: Disable partition and parallelRes macros.
  HyPRISM-SeqTest-Only: Enable partition; disable parallelRes.
  HyPRISM: Enable both partition and parallelRes macros.
*The implementation has been done using OpenMP, use command export OPENMP=1 before compiling using make command.
*Run application with “-s” flag.
Example:   ./HyperHyPRISM -s <input file>
