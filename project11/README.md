Option A: Profile hidden Markov models

# Introduction

This project extends the provided `HMM.py` code base into a **profile hidden Markov model (profile HMM)**. A profile HMM is built from a multiple sequence alignment (MSA) of related protein sequences and is then used to score and align new sequences (Krogh et al., 1994; Eddy, 1998).

In Projects 08–10 every hidden state stood for a *kind* of region (CpG island vs. genome, exon vs. intron, high vs. low GC), any state could follow any other, and every state emitted one letter at every position. In a profile HMM each state stands for a *position* in a conserved motif instead:

-   a **match** state M*k* emits the letter expected at motif position *k*,
-   an **insert** state I*k* emits extra letters that some sequences have between positions *k* and *k*+1,
-   a **delete** state D*k* is **silent**: it emits nothing and lets a sequence skip position *k*.

The states run strictly left to right, from Begin (M0) to End (M*L*+1). Because the MSA already tells us which state produced each letter, the probabilities are estimated by **counting** (with pseudocounts), not by Baum-Welch.

Our program does this in 4 stages:

1.  MSA parsing and column classification
2.  Profile HMM topology construction
3.  Parameter estimation from labelled columns
    a.  Labelled paths
    b.  Emission, Transition and Initial probabilities
4.  Integration with HMM.py
    a.  Forward / Viterbi with silent states
    b.  Log-odds score and threshold

# Documentation and Results

### Requirements

-   Python 3.14
-   Jupyter Notebook
-   `numpy`, `pandas` (used by the provided `HMM.py`)

### Usage

Keep HMM.py, project11.ipynb, and the three FASTA files in the same folder. There are two ways to run the project.

1.  Open project11.ipynb in Jupyter (or PyCharm) and run all cells from the top. It builds a profile HMM from each training MSA, exports their parameters, scores every sequence in phmm_test_sequences.fasta, interprets a Viterbi path, and runs the tests.
2.  Run this command line:

```         
python HMM.py phmm_train_motif1.fasta phmm_test_sequences.fasta
```

### Project structure

```         
project11/
├── HMM.py                        # provided code base, reorganized, plus our ProfileHMM code
├── project11.ipynb               # demonstration notebook
├── README.md
├── phmm_train_motif1.fasta
├── phmm_train_motif2.fasta
└── phmm_test_sequences.fasta
```

### Data

Three FASTA files were provided:

1.  `phmm_train_motif1.fasta`: 4 aligned sequences, 5 columns, with gaps (`-`)
2.  `phmm_train_motif2.fasta`: 5 aligned sequences, 6 columns, more variation and gaps
3.  `phmm_test_sequences.fasta`:6 unaligned sequences: 3 expected positives, 3 negatives

The test file has no gaps and is not an alignment, so it is only used in Stage 4b (scoring), never in Stage 1.

### Output and Result interpretation

The full output is detailed in project11.ipynb demonstration notebook

### Design:

### Problems in the provided `HMM.py`

These are marked with `NOTE (Project 11)` comments in the file:

-   The `hidden_states` setter joins a list into one string, so `["M1", "I1"]` becomes `"M1I1"` and is read back one character at a time.
-   The `trans_probs` setter requires every state to list every other state (a full square table).
-   The `emit_probs` setter requires every state's emissions to sum to 1, which silent states cannot do.
-   `forward` and `backward` use plain probabilities (no logs) and have no End state.
-   `viterbi` builds the path by adding state names onto one string.
-   `baum_welch` has no maximum number of iterations.

### How we handled underflow

# Pseudocode

We reorganized HMM.py so that it reads in the same order as this README. The provided code is unchanged; only section headers and comments were added. Our profile HMM code is added after it:
```
HMM.py
PART 0  Imports and print helpers                      (provided)
PART 1  BaseHMM: store and check the model             (provided)
PART 2  HMM: Forward, Backward, Forward-Backward,
        Viterbi, Baum-Welch                            (provided)
PART 3  Profile HMM                                    (ours)
          Step 1.  MSA parsing and column classification
          Step 2.  Profile HMM topology construction
          Step 3.  Parameter estimation (labelled paths, emissions, transitions)
          Step 4.  Integration with HMM.py (Forward / Viterbi, log-odds)
PART 4  Run the file from the terminal
```
Step 1: MSA parsing and column classification
```
# input: phmm_train_motif1.fasta
#   >seq1   >seq2   >seq3   >seq4
#   VG--H   V---N   VE--D   IAADN
#
# output:
#   col  letters  gaps  state
#    1   V V V I    0    M1
#    2   G - E A    1    M2
#    3   - - - A    3    I2
#    4   - - - D    3    I2
#    5   H N D N    0    M3       L = 3
```
```
def read_fasta(path):
    for each line in the file:
        # a ">" line starts a new sequence
        if line starts with ">": start a new record, name = line without ">"
        else: add line to the current sequence
    if no records: raise error "no sequences found"
    return records

def check_equal_length(records):
    # an MSA must be a rectangle: same length, gaps included
    if lengths differ: raise error "different aligned lengths"
    return the length

def classify_columns(records):
    check_equal_length(records)
    match_count = 0
    for each column:
        letters = this column's letter in every sequence
        gaps = number of "-" in letters
        # fewer than half gaps -> match column
        if gaps < (number of sequences) / 2:
            match_count += 1
            state = "M" + match_count
        # otherwise insertion: belongs after the last match column
        else:
            state = "I" + match_count
    L = match_count
    return one row per column, and L
```
Step 2: Profile HMM topology construction
```
# input: L from Step 1 (motif1 -> L = 3)
# output:
#   hiddenstates = M0, I0, M1, I1, D1, M2, I2, D2, M3, I3, D3, M4   (3L + 3 = 12)
#   allowed = {"M0": [M1, I0, D1], "I0": [I0, M1, D1], ..., "D3": [M4, I3], "M4": []}
```
```
def build_states(L):
    # Begin, then the insert state before column 1
    states = [M0, I0]
    for k from 1 to L:
        add M_k, I_k, D_k
    # End
    add M_(L+1)
    return states

def allowed_next(state, L):
    # End has no moves out
    if state is M_(L+1): return nothing
    if state is M_k: moves = M_(k+1), I_k, D_(k+1)
    if state is I_k: moves = I_k, M_(k+1), D_(k+1)
    if state is D_k: moves = D_(k+1), M_(k+1), I_k
    # no delete state after the last column
    remove D_(L+1)
    return moves
```
Step 3: Parameter estimation from labelled columns
```
Step 1 ──► sequences, column table, L ──┬──► 3a ──► paths ──┐
                                        │                    ├──► 3c ──► trans_probs, init_probs
                                        │   Step 2 ──► hiddenstates, allowed moves ──┘
                                        │
                                        └──► 3b ──► emit_probs
#   input:
#   from Step 1: sequences, column table (M1, M2, I2, I2, M3), L = 3
#   from Step 2: hiddenstates (12 states), allowed moves
#   settings:    alphabet = 20 amino acids, pseudocounts b = a = 1
```
a. Labelled paths
```
#  output:
#   VG--H  ->  M0 M1 M2 M3 M4
#   V---N  ->  M0 M1 D2 M3 M4
#   VE--D  ->  M0 M1 M2 M3 M4
#   IAADN  ->  M0 M1 M2 I2 I2 M3 M4
```
```
def label_paths(records, columns, L):
    for each sequence:
        path = [M0]
        for each column (number k):
            # letter in a match column
            if match and letter: add M_k
            # dash in a match column = skipped a step
            if match and dash: add D_k
            # letter in an insert column = extra letter
            if insert and letter: add I_k
            # dash in an insert column = nothing to record
        add M_(L+1)
    return one path per sequence
```
b. Emission probabilities
```
#   output (b = 1, 20 amino acids):
#   M1: V 4/24, I 2/24, others 1/24
#   I0-I3 (shared): V 4/33, N 3/33, ...
#   D, M0, M4: silent
```
```
def estimate_emissions(records, columns, alphabet, b = 1):
    # match states: letters in that column, gaps excluded
    for each match column M_k:
        for each letter:
            emit[M_k][letter] = (count + b) / (residues + b * size of alphabet)
    # insert states: one background table from every residue in the file
    for each letter:
        background[letter] = (count + b) / (all residues + b * size of alphabet)
    for k from 0 to L:
        emit[I_k] = background
    return emit
```
c. Transition and initial probabilities
```
#   output (a = 1):
#   M0 -> M1 5/7, I0 1/7, D1 1/7
#   M1 -> M2 4/7, I1 1/7, D2 2/7
#   init: M0 = 1.0, all others 0.0
```
```
def estimate_transitions(paths, allowed, a = 1):
    # count every move in the 3a paths, including moves into and out of D
    for each path:
        for each neighbouring pair (s, next):
            count[s][next] += 1
    # pseudocount on allowed moves only, then divide by the row total
    for each state s:
        total = sum of counts over allowed[s] + a * (number of allowed moves)
        for each next in allowed[s]:
            trans[s][next] = (count[s][next] + a) / total
        # forbidden moves stay exactly 0
        every other move = 0.0
    # fixed, not counted: every path starts at Begin
    init[M0] = 1.0, all others 0.0
    return trans, init
```
# Reflection narrative

## What went right:

### Program worked

### How our code answers the project's questions and design questions

## Our Limitations and how it could be improved:

-   The training sets are tiny (4 and 5 sequences), so most probabilities are driven by the pseudocounts, not the data.

## What we still didn't understand:

## Personal Reflection:

# Appendix (AI usage, citations, etc.)

### AI usage

### Citations
