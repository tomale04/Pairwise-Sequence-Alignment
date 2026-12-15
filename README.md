# Pairwise-Sequence-Alignment
These files contain a simple implementation of the Smith-Waterman sequence alignment algorithm using dynamic programming. Given a scoring scheme, the goal is to find an optimal alignment between two amino-acid sequences by introducing gap characters `'-'` in either sequence. The scoring scheme is typically set up to reward favourable matches between amino-acids (e.g. cystine-cystine), and to penalize unfavourable matches (e.g. glyicine-leucine) and gaps. The implementation allows for an affine gap penalty which penalizes gap openigs more than gap extensions.

Input instructions can be found in examples/alignment.example.input.annotated. To run the algorithm, follow the instructions in execute.txt
