Option A: Profile hidden Markov models

# Introduction

This project extends the provided `HMM.py` code base into a **profile hidden Markov model (profile HMM)**. A profile HMM is built from a multiple sequence alignment (MSA) of related protein sequences and is then used to score and align new sequences (Krogh et al., 1994; Eddy, 1998).

In Projects 08–10 every hidden state stood for a *kind* of region (CpG island vs. genome, exon vs. intron, high vs. low GC), any state could follow any other, and every state emitted one letter at every position. In a profile HMM each state stands for a *position* in a conserved motif instead:

-   a **match** state M*k* emits the letter expected at motif position *k*,
-   an **insert** state I*k* emits extra letters that some sequences have between positions *k* and *k*+1,
-   a **delete** state D*k* is **silent**: it emits nothing and lets a sequence skip position *k*.

The states run strictly left to right, from Begin (M0) to End (M*L*+1). Because the MSA already tells us which state produced each letter, the probabilities are estimated by **counting** (with pseudocounts), not by Baum-Welch.

Our program does this in 7 stages (the same numbering is used in `HMM.py` and the notebook):

1.  Read the MSA and classify columns
2.  Build the states and allowed moves
3.  Label each sequence with its path
4.  Count letters → emission probabilities
5.  Count moves → transition and initial probabilities
6.  Forward and Viterbi with silent states
7.  Log-odds score and threshold

# Documentation and Results

### Requirements

-   Python 3.14
-   Jupyter Notebook
-   `numpy`, `pandas` (used by the provided `HMM.py`), `matplotlib` (one plot in the notebook)
-   Optional: `ujson`. Without it, the provided `to_json()` writes the exported numbers as text (for example `"0.091"`).

### Usage

Keep `HMM.py`, `project11.ipynb`, and the three FASTA files in the same folder. There are two ways to run the project.

1.  Open `project11.ipynb` in Jupyter (or PyCharm) and run all cells from the top. It builds a profile HMM from each training MSA, exports their parameters, scores every sequence in `phmm_test_sequences.fasta`, interprets the Viterbi paths, and runs the tests (62 checks).
2.  Run this command line:

```
python HMM.py phmm_train_motif1.fasta phmm_train_motif2.fasta --test phmm_test_sequences.fasta
```

It prints the column classification for each MSA, then a score table for the test sequences against each model.

### Project structure

```
project11/
├── HMM.py                        # provided code base (unchanged) plus our ProfileHMM code
├── project11.ipynb               # demonstration notebook and tests
├── README.md
├── pseudocode.md
├── phmm_train_motif1.fasta
├── phmm_train_motif2.fasta
├── phmm_test_sequences.fasta
├── motif1_params.json            # exported parameters (written by the notebook)
└── motif2_params.json
```

### Data

Three FASTA files were provided:

1.  `phmm_train_motif1.fasta`: 4 aligned sequences, 5 columns, with gaps (`-`)
2.  `phmm_train_motif2.fasta`: 5 aligned sequences, 6 columns, more variation and gaps
3.  `phmm_test_sequences.fasta`: 6 unaligned sequences, all 5 letters long: 3 expected positives (`test_pos_*`), 3 negatives (`test_neg_*`)

The test file has no gaps and is not an alignment, so it is only used in Stage 7 (scoring), never in Stage 1.

### Output and result interpretation

The full output is in `project11.ipynb`. The two models:

| Model | L | States | Silent states |
|---|---|---|---|
| Motif 1 | 3 (columns 3 and 4 are insert columns, both I2) | 12 | M0, D1, D2, D3, M4 |
| Motif 2 | 6 (no insert columns) | 21 | M0, D1 to D6, M7 |

The learned numbers match the worked example in the course notes: M1 emits V with 4/24, M2 emits G with 2/23, every insert state emits V with 4/33, M0 → M1 is 5/7, and M1 → D2 is 2/7.

**Scores of the test sequences** (log-odds in natural logs; cutoff = 1% false-positive rate, see Design):

| Sequence | Motif 1 log-odds | Motif 1 call | Motif 2 log-odds | Motif 2 call |
|---|---|---|---|---|
| test_pos_1 `VGQDH` | −0.286 | motif | −2.977 | – |
| test_pos_2 `VGEDH` | 0.313 | motif | −2.863 | – |
| test_pos_3 `IALDN` | −0.402 | motif | −0.084 | – |
| test_neg_1 `MKTRP` | −3.928 | – | −0.890 | – |
| test_neg_2 `AAAAA` | −0.334 | **motif (false positive)** | 2.128 | **motif (false positive)** |
| test_neg_3 `WQERT` | −3.329 | – | −2.613 | – |
| cutoff | −0.502 | | 0.408 | |

-   **Motif 1** finds all three positives and rejects `MKTRP` and `WQERT`.
-   **Motif 2** rejects all three motif 1 positives, as it should: they belong to a different family.
-   **`AAAAA` is a false positive for both models.** A is common in the training data (`IAADN` has two A's, and motif 2 has A in three of its six columns), so a run of A's looks plausible to a model trained on 4–5 sequences. Real tools such as HMMER filter low-complexity, repetitive sequences for this reason. We report it rather than move the cutoff to hide it.

**An interpreted Viterbi path.** `VGQDH` is 5 letters long, but motif 1 has only 3 positions, so 2 letters must be extras:

```
VGQDH -> M0 M1 M2 I2 I2 M3 M4
  V  M1  match
  G  M2  match
  Q  I2  insert
  D  I2  insert   (the insert state loops once: I2 -> I2)
  H  M3  match
```

This is the same layout as the training sequence `IAADN`, whose extra A and D also sit in I2. No position is skipped, so the path uses no delete state. Against motif 2 (6 positions), the same 5 letters need one skipped position instead: `V:M1 G:M2 Q:M3 -:D4 D:M5 H:M6`.

## Design

### Problems in the provided `HMM.py`

These are marked with `NOTE (Project 11)` comments in the file:

-   The `hidden_states` setter joins a list into one string, so `["M1", "I1"]` becomes `"M1I1"` and is read back one character at a time.
-   The `trans_probs` setter requires every state to list every other state (a full square table).
-   The `emit_probs` setter requires every state's emissions to sum to 1, which silent states cannot do.
-   `forward` and `backward` use plain probabilities (no logs) and have no End state.
-   Every method in `HMM` assumes every state emits one letter at every position.
-   `viterbi` builds the path by adding state names onto one string.
-   `baum_welch` has no maximum number of iterations.
-   The class names and method names differ from the assignment text: the file has `BaseHMM` (not `HMMBase`), `forward_backward`, and `baum_welch`.
-   PyCharm reports "unresolved reference" errors for the class-level `__all__` lists. These are false alarms; the code runs.

### How we handled silent states

We **extended** `HMM.py` with a new `ProfileHMM` class and left the provided code unchanged. The provided `forward` and `viterbi` cannot be used as they are, because they assume every state emits a letter at every step. Following the course notes (*ProfileHMMs.html*), `ProfileHMM` has its own `forward` and `viterbi`:

-   The table has one row per number of letters read (row 0 = nothing read yet).
-   An **emitting** state (M, I) uses up letter *i*, so it looks back to row *i* − 1.
-   A **silent** state (D) uses up nothing, so it looks at the **same** row *i*. A silent state "lives" at the same time step as the last letter emitted.
-   States are visited in left-to-right order. Because the model only moves forward, a delete state's predecessors in the same row (M*k*−1, I*k*−1, D*k*−1) are always filled in first, and a chain of deletes can never loop back on itself.
-   Every path starts at Begin in row 0; End is reached from the last row without using a letter.

`ProfileHMM` **wraps** its tables instead of inheriting from `HMM` (the assignment allows either). If it inherited, assigning `hidden_states` or `emit_probs` would run `BaseHMM`'s setters, which join the state names and reject the silent states. Silent states are simply left out of `emit_probs`, as the assignment suggests.

We also considered keeping the provided methods by transforming the model first (folding each chain of deletes into one direct move, adding an End state that emits a special letter, and renaming every state to one character). This is possible because there is exactly one delete route between any two states, but it is harder to read and to check, and the provided `viterbi` would still need its glued path taken apart. Following the course notes was the clearer choice.

**Checks** (in the notebook): Forward equals the sum over every possible path, and Viterbi equals the best of them, for 7 sequences (listing up to 8,989 paths by brute force); the empty sequence has probability 1/7 × 1/3 × 1/4 × 1/2 = 1/168 (it can only skip every position); and Viterbi recovers the hand-labelled paths of all four motif 1 training sequences, including `V---N` through D2.

### How we handled underflow

Our `forward` and `viterbi` work in natural logs, as in Projects 08–10: products become sums, and adding probabilities stored as logs uses `log_sum_exp`, which factors out the largest value so nothing rounds to 0. A probability of 0 (a forbidden move) is stored as −∞. A 1,500-letter sequence still gets a real log probability (about −5,121).

### Column rule

A column is a match column if **fewer than half** of the sequences have a gap (the assignment's rule). The course slides use "at most 50% gaps"; the two only differ when a column is exactly half gaps, which does not happen in either training file. With these files, a cutoff of 30%, 50%, or 70% gives the same L (3 and 6), because every column is either at most 25% or at least 75% gaps. A lower cutoff would turn more columns into insert columns (smaller L, less specific model); a higher one would turn gappy columns into match states that many sequences skip.

### Pseudocounts

-   Emissions: b = 1 added to each of the 20 amino acids, so the denominator is total + 20b (it would be total + 4b for DNA).
-   Transitions: a = 1 added to each **allowed** move only, so the denominator is the total moves out + a × (number of allowed moves), usually 3. If the pseudocount were added to every state in the model, forbidden moves such as M1 → M3 (skipping without a delete) or M3 → M1 (going backwards) would get a non-zero probability.
-   So the only exact zeros in the model are forbidden moves, which is what they should be. States no sequence ever visited (like D1 in motif 1) get their probabilities split evenly by the pseudocounts.
-   Insert states share one background distribution from every letter in the training file.

### Background model and threshold

**Score.** The raw Forward probability shrinks with every letter, so it cannot compare sequences of different lengths. We use the **log-odds** score: log P(sequence | profile) − log P(sequence | background).

**Background.** Each letter is drawn independently with probability 1/20. We did not use the training letters as the background: they come from the motif itself, so they cancel much of the signal. With that background, every motif 1 test sequence scores below 0 and the negative `MKTRP` outscores all three positives (shown in the notebook).

**Threshold.** We first planned a cutoff of 0 ("more likely under the family than at random"). It called only 1 of the 3 positives against motif 1: with 4 training sequences and a pseudocount of 1, the letter probabilities are fairly flat, so even true members score close to 0. Rather than pick a cutoff by looking at the test scores, which would tune it to the test file, we set it **from random sequences only**:

1.  Draw 10,000 random sequences of the same length as the query from the background (fixed seed).
2.  Score each against the model.
3.  Put the cutoff where only 1% of them pass (a 1% false-positive rate).

The rule (1%) is fixed in advance and the number comes from data the test file never touches. Evidence that it is not tuned: on a fresh set of 10,000 random sequences with a different seed, 1.15% (motif 1) and 1.16% (motif 2) pass. We also report a p-value: the share of random sequences that score at least as high.

# Pseudocode

We reorganized `HMM.py` so that it reads in the same order as this README. The provided code is unchanged; only section headers and comments were added. Our profile HMM code is added after it:

```
HMM.py
PART 0  Imports and print helpers                      (provided)
PART 1  BaseHMM: store and check the model             (provided)
PART 2  HMM: Forward, Backward, Forward-Backward,
        Viterbi, Baum-Welch                            (provided)
PART 3  Profile HMM                                    (ours)
          Stage 1.  Read the MSA and classify columns
          Stage 2.  Build the states and allowed moves
          Stage 3.  Label each sequence with its path
          Stage 4.  Count letters -> emit_probs
          Stage 5.  Count moves -> trans_probs, init_probs
          ProfileHMM class (Stages 1-5 together)
          Stage 6.  Forward / Viterbi with silent states   (methods of ProfileHMM)
          Stage 7.  Log-odds score and threshold           (methods of ProfileHMM)
PART 4  Run the file from the terminal
```

Stage 1: Read the MSA and classify columns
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
    return one row per column (L = match_count)
```
Stage 2: Build the states and allowed moves
```
# input: L from Stage 1 (motif1 -> L = 3)
# output:
#   states = M0, I0, M1, I1, D1, M2, I2, D2, M3, I3, D3, M4   (3L + 3 = 12)
#   allowed = {"M0": [M1, I0, D1], "D2": [M3, I2, D3], "D3": [M4, I3], "M4": []}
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
    k = the number in the state's name
    # the same for M_k, I_k and D_k
    moves = M_(k+1), I_k
    # no delete state after the last column
    if k + 1 <= L: add D_(k+1)
    return moves

def predecessors(L):
    # the moves turned around: which states can move INTO each state
    for each state s, for each next in allowed_next(s): add s to into[next]
    return into
```
Stage 3: Label each sequence with its path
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
        for each column:
            # the state number comes from Stage 1 (column 5 is M3, not M5)
            k = the number in this column's state
            # letter in a match column
            if match and letter: add M_k
            # dash in a match column = skipped a position
            if match and dash: add D_k
            # letter in an insert column = extra letter
            if insert and letter: add I_k
            # dash in an insert column = nothing to record
        add M_(L+1)
    return one path per sequence
```
Stage 4: Emission probabilities
```
#   output (b = 1, 20 amino acids):
#   M1: V 4/24, I 2/24, others 1/24
#   I0-I3 (shared): V 4/33, N 3/33, ...
#   D, M0, M4: silent (left out)
```
```
def estimate_emissions(records, columns, L, alphabet, b = 1):
    # match states: letters in that column, gaps excluded
    for each match column M_k:
        for each letter in the alphabet (all 20, seen or not):
            emit[M_k][letter] = (count + b) / (residues + b * size of alphabet)
    # insert states: one background table from every residue in the file
    for each letter in the alphabet:
        background[letter] = (count + b) / (all residues + b * size of alphabet)
    for k from 0 to L:
        emit[I_k] = background
    return emit, background
```
Stage 5: Transition and initial probabilities
```
#   output (a = 1):
#   M0 -> M1 5/7, I0 1/7, D1 1/7
#   M1 -> M2 4/7, I1 1/7, D2 2/7
#   init: M0 = 1.0, all others 0.0
```
```
def estimate_transitions(paths, L, a = 1):
    # count every move in the Stage 3 paths, including moves into and out of D
    for each path:
        for each neighbouring pair (s, next):
            count[s][next] += 1
    # pseudocount on allowed moves only, then divide by the row total
    for each state s:
        moves = allowed_next(s)
        total = sum of count[s][m] over moves + a * (number of moves)
        for each m in moves:
            trans[s][m] = (count[s][m] + a) / total
        # forbidden moves are never created, so they are exactly 0
    # fixed, not counted: every path starts at Begin
    init[M0] = 1.0, all others 0.0
    return trans, init
```
Stage 6: Forward and Viterbi with silent states (methods of `ProfileHMM`)
```
#   input:  a sequence x_1 .. x_n
#   output: forward -> log P(x | model);  viterbi -> best path and its log probability
#   example: VGQDH -> M0 M1 M2 I2 I2 M3 M4
```
```
def forward(sequence):
    F = table with rows 0..n, every entry log(0) = -inf
    F[0][Begin] = 0                                   # log(1)
    for i from 0 to n:
        for each state s in left-to-right order (not Begin, not End):
            if s is silent (D):  prev_row = i,     emit = 0
            elif i == 0:         skip               # an emitting state needs a letter
            else:                prev_row = i - 1, emit = log e_s(x_i)
            F[i][s] = emit + log-sum over p in predecessors(s) of (F[prev_row][p] + log a(p, s))
    # End is silent: reached after the last letter
    return log-sum over p in predecessors(End) of (F[n][p] + log a(p, End))

def viterbi(sequence):
    same as forward, but:
        max instead of log-sum
        remember (best predecessor, its row) in each cell
    termination: the best state to leave for End
    traceback: follow the remembered (state, row) pairs back to Begin
               (a D state keeps the same row)
    return the path as a list from Begin to End, and its log probability
```
Stage 7: Log-odds score and threshold (methods of `ProfileHMM`)
```
#   output: one row per test sequence: log-odds, cutoff, p-value, call, Viterbi path
```
```
def log_odds(sequence):
    background = 1/20 for every letter
    return forward(sequence) - sum of log background[letter]

def threshold(length, fpr = 0.01):
    # uses random sequences ONLY, never the test file
    null = log_odds of 10,000 random sequences of this length (fixed seed)
    sort null
    return the score that only fpr (1%) of them exceed

def score(sequence):
    cutoff = threshold(length of sequence)
    p_value = share of the random scores >= log_odds(sequence)
    call = "motif" if log_odds(sequence) > cutoff
    return log-odds, cutoff, p-value, call, viterbi path
```

# Reflection narrative

## What went right:

### Program worked

All 62 checks in the notebook pass. Every learned probability matches the worked example in the course notes, Forward and Viterbi agree with a brute-force list of every possible path, and the motif 1 model finds all three positive test sequences while rejecting two of the three negatives.

### How our code answers the project's questions and design questions

-   **Why can a profile find distant relatives that pairwise alignment misses?** It is learned from the whole family, so it knows which positions are conserved (a match there counts a lot) and which vary (a mismatch there barely counts), and where gaps are common.
-   **What can a profile HMM represent that a PWM cannot?** Insertions and deletions, with their own probabilities at each position. A 3-column PWM cannot score `VGQDH` (5 letters) against motif 1; our model places Q and D in I2.
-   **What breaks when a state emits nothing, and when does a silent state live?** The provided recursion multiplies by an emission and steps back one letter for every state. A delete state has no emission and lives at the same step as the last letter emitted (see "How we handled silent states").
-   **Could a chain of deletes loop back?** No: D*k* only moves to D*k*+1. Without that, a silent loop could go around forever without reading a letter.
-   **What length distribution does an insert self-loop imply?** Geometric: P(length *k*) = (1 − *p*) *p*^(*k*−1), where *p* = P(I → I). In motif 1, I2 → I2 = 2/5, so the average insert at I2 is 1 / (1 − 0.4) ≈ 1.7 letters.
-   **Which insert state does an insert column belong to?** I*k*, where *k* is the number of match columns to its left: I0 before the first match column, I*L* after the last.
-   **Do the example's state counts agree?** No. The example `hiddenstates` list has 3L + 2 = 11 states and leaves out I0, which its `trans_probs` and `emit_probs` both use. With I0 there are 3L + 3 = 12. The example's M0 → D1 = 0.0 is also wrong: it is an allowed move, so with a pseudocount it gets 1/7.

## Our Limitations and how it could be improved:

-   The training sets are tiny (4 and 5 sequences), so most probabilities are driven by the pseudocounts, not the data. This is why true members score close to 0 and why every 5-letter test sequence gets the same path shape within a model: the letter probabilities are fairly flat, so the transitions decide the path.
-   `AAAAA` is a false positive for both models. A low-complexity filter, more training sequences, or smaller pseudocounts (chosen without the test file) could help.
-   The cutoff is computed separately for each query length, by scoring 10,000 random sequences. That is fine for 6 test sequences of length 5, but slow for a large database; an analytic score distribution (as in HMMER) would be faster.
-   The background is uniform (1/20). Real amino acid frequencies from a large protein database would be more realistic.
-   We did not implement the optional Baum-Welch retraining for the profile HMM.

## What we still didn't understand:
1. How to choose the pseudocount: We used 1, as in the course example, but with only 4–5 training sequences it seems to flatten the letter probabilities so much that real family members score close to random. We don't know how to pick a better value without tuning it on the test file. 
2. Why every test sequence got the same path: Within each model, all six test sequences got the same Viterbi path shape, even the negatives. We think the transitions decide the path when the emissions are this flat, but we're not fully sure. 
3. Choosing match columns properly: We used the 50% gap rule. We read that a principled method chooses the columns that make the alignment most likely, but we didn't understand it well enough to use it. 
4. How real tools set the threshold: We set our cutoff by scoring 10,000 random sequences. HMMER calculates E-values directly instead, and we don't yet understand how. 
5. Filtering repetitive sequences: AAAAA passed both models. We know tools filter low-complexity sequences, but not how they decide what counts as low complexity. 
6. Baum-Welch for a profile HMM: We didn't do the optional retraining. We're still unsure how expected counts work when some states are silent.

## Personal Reflection:
###Trang Do:
At first, I needed a refresher on the basics: how motifs work, what insertions and deletions look like in an alignment, and how a profile HMM differs from the two-state HMMs in Projects 08–10. The key idea was that each state is a place in the motif, not a kind of region. As in the previous HMM projects, what helped most was working through the model by hand with Dianah, using step-by-step simulations that Claude created and guided. Filling in the diagram ourselves made the mechanics much less intimidating, and they clicked quickly.

The algorithm itself is no longer the hardest part for me. What I still needed guidance on was everything around it: answering the design questions, deciding what to test and how, choosing the background model and threshold, and explaining our choices. For now, that happens through long back-and-forth conversations with Claude, where I keep asking questions until each decision makes sense.

The course moves quickly, so there was little time to learn these skills on my own. I'm getting more comfortable with each project, and I want to keep practising them so that over time I can make and defend these choices myself.

### Dianah Kasemire:
This project was a challenge to take on. We had the option to redo Gibbs sampling, but after everything we had learned about HMMs, we wanted to challenge ourselves with profile HMMs. Trang and I met twice to understand the concepts of the project, which was really helpful in writing the pseudocode. This project definitely took a long time, and the calculations were confusing at first.
What helped most was working through the small example by hand before writing any code. Counting the letters in each column to get emissions like 4/24 made sense quickly, but the transitions took longer. At first I thought the count for M1 → M2 meant counting V → G, and it took me a while to see that transitions only care about the states a sequence moves through, not the letters. The insert states were confusing in the same way: I didn't understand why V had an insertion probability when V was never inserted, until I realised every insert state needs a probability for all 20 amino acids and uses how common each letter is overall.
The hardest idea was the delete states. Because they don't produce a letter, the HMM code we had from earlier projects could not handle them, and we were unsure whether we were allowed to change it. Once we understood that "extending" HMM.py meant adding a new ProfileHMM class next to the original code instead of editing it, the structure of the project became much clearer. Writing a check for every stage, and comparing our numbers to the worked example, gave me confidence that each piece was right before moving on.
The results also taught me something. I expected a cutoff of 0 to separate the positive and negative test sequences, but with only four training sequences, even real family members scored close to 0. Setting the cutoff from random sequences instead, and seeing AAAAA still get through as a false positive, showed me how much a model depends on having enough training data. Overall, this project helped me connect what we learned about Forward and Viterbi to a real tool that is used to annotate new proteins.

# Appendix (AI usage, citations, etc.)

### AI usage

We used Claude (Anthropic) throughout this project, first to learn the concepts and then to help write and check the code and README.
1. Learning the concepts: Before writing any code, we used Claude to explain profile HMMs in simple terms, what they are, why a profile can find distant family members that one-to-one alignment misses, and how insertions and deletions differ. It walked through worked examples, starting with a small 4-sequence DNA example (counting letters per column, scoring a sequence against random chance), then going step by step through our professor's example from ProfileHMMs.html and checking his numbers. We asked follow-up questions whenever something didn't make sense, such as why V has an insertion probability even though V was never inserted, why D2 exists, and why the count for M1 → M2 is 3 (transitions count states, not letters). 
2. Practising by hand: Claude built interactive practice boards that we worked through together in a meeting. One stepped each training sequence through its path of match, insert and delete states while tallying the transitions. In the other, we filled in the emission and transition counts and probabilities for each state ourselves and checked our answers. Working through these side by side helped us understand the calculations before we coded them.
3. Understanding the assignment and code base: Claude explained the assignment in plain language, walked through the reorganized HMM.py, explained the problems marked NOTE (Project 11), and helped us work out what "extend HMM.py" and "don't modify the methods" meant together. It also helped us work through short answers to the "Questions to consider," which we used as notes.
4. Code: Claude explained the provided HMM.py and why its methods can't handle silent states, reviewed our README draft and pseudocode, and guided us to correct the code for Stages 2–7 following the course notes. We ran each stage and compared the results to the numbers we had worked out by hand.
5. Threshold and writing: Claude suggested setting the cutoff from random sequences after a cutoff of 0 missed two positives.

### Citations

-   Durbin, R., Eddy, S. R., Krogh, A., & Mitchison, G. (1998). *Biological sequence analysis: Probabilistic models of proteins and nucleic acids.* Cambridge University Press.
-   Eddy, S. R. (1998). Profile hidden Markov models. *Bioinformatics, 14*(9), 755–763.
-   Eddy, S. R. (2011). Accelerated profile HMM searches. *PLoS Computational Biology, 7*(10), e1002195.
-   Krogh, A., Brown, M., Mian, I. S., Sjölander, K., & Haussler, D. (1994). Hidden Markov models in computational biology: Applications to protein modeling. *Journal of Molecular Biology, 235*(5), 1501–1531.
-   Mistry, J., Chuguransky, S., Williams, L., Qureshi, M., Salazar, G. A., Sonnhammer, E. L. L., Tosatto, S. C. E., Paladin, L., Raj, S., Richardson, L. J., Finn, R. D., & Bateman, A. (2021). Pfam: The protein families database in 2021. *Nucleic Acids Research, 49*(D1), D412–D419.
-   Rabiner, L. R. (1989). A tutorial on hidden Markov models and selected applications in speech recognition. *Proceedings of the IEEE, 77*(2), 257–286.
