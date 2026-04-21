# Codon Optimization (DEAP Genetic Algorithm)

Python-based codon optimization tool that uses DEAP (genetic algorithms) to evolve an expression-ready coding DNA sequence for a given protein. It optimizes synonymous codon choices toward a target codon-usage preference while strictly preserving the amino-acid sequence.

## What it does
Given an amino-acid (protein) sequence, the program generates DNA coding sequences that:
- encode the same protein (no amino-acid changes)
- explore many synonymous codon combinations
- score candidates with a fitness function (e.g., codon usage / CAI-like preference, GC constraints, etc.)
- iteratively improves the sequence using GA operators (selection, crossover, mutation)

## Features
- Genetic algorithm optimization via DEAP
- Protein → DNA back-translation using synonymous codons
- Fitness function 
- Produces an optimized DNA coding sequence as output

## Notes
This project is for learning/research purposes. For real-world gene design, additional constraints are often required (restriction sites, repeats, mRNA structure, regulatory motifs, etc.). 
