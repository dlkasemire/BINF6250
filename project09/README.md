# Introduction

This project extends our Project 08 `HMM` class with three new algorithms: Forward, Backward, and Forward-Backward. Viterbi (Project 08) answered "what is the single best path of hidden states?" Project 09 answers two new questions about **every** path at once:

1.  **Evaluation:** how likely is the whole observation sequence under the model, counting every possible path? (Forward and Backward, Rabiner's (1989) evaluation problem)
2.  **Posterior probabilities:** how sure can we be about the state at each position, given the whole sequence? (Forward-Backward)

Our program does this in five stages:

1.  Set up and check the model: unchanged from Project 08.

2.  Shared helpers:
    -   one input check for every algorithm
    -   one left-to-right sweep that both Viterbi and Forward use, so the `max`-based and `sum`-based recursions are not two copies of the same loop
    -   a safe log-sum-exp, shared by Forward and Backward

3.  Forward: sweep left to right, adding every way into each cell, then add up the last column to get the probability of the whole sequence.

4.  Backward: sweep right to left, adding every way out of each cell to the end, then fold in the initial probability and the first emission probability to get the same probability.

5.  Forward-Backward: combine the two tables to get the posterior probability of each state at each position. This table is the end-point of the project; we do not turn it into a decoded path.

# Documentation and Results

### Requirements

-   Python 3.14
-   Jupyter Notebook
-   `math` and `itertools` (standard library)

### Usage

Open `project09.ipynb` in Jupyter and run all cells in order, top to bottom (Kernel → Restart & Run All). The notebook is split into:

1.  Imports and settings: `math`, `itertools`, `NEG_INF`, `TOLERANCE`, `LOG_TOLERANCE`
2.  The `HMM` class:
    -   From Project 08: `__init__()`, `safe_log()`, `_validate()`, `_convert_to_logs()`, `viterbi()`
    -   New helpers: `_check_sequence()`, `log_sum_exp()`, `_sweep_left_to_right()`
    -   New algorithms: `forward()`, `backward()`, `forward_backward()`
3.  Demonstration on the example data
4.  Exploration: posterior table vs. Viterbi
5.  Tests: one cell with every test, each printing PASS or FAIL

Example call:

```         
hmm = HMM(init_probs, trans_probs, emit_probs)
forward_table, log_px = hmm.forward("ATGCAA")
backward_table, log_px_back = hmm.backward("ATGCAA")
result = hmm.forward_backward("ATGCAA")
result["posterior"][0]["E"]     # chance position 1 is in state E
```

### Project structure

```         
project09/
├── project09.ipynb
├── README.md
```

### Data

There is no data file. We used the four example data structures from the project description:

```         
# E = Exon and I = Intron (note: in Project 08, "I" meant CpG Island)
obs = "ATGCAA"
init_probs  = {"E": 0.6, "I": 0.4}
trans_probs = {"E": {"E": 0.8, "I": 0.2}, "I": {"E": 0.3, "I": 0.7}}
emit_probs  = {"E": {"A": 0.3, "C": 0.2, "G": 0.2, "T": 0.3},
               "I": {"A": 0.1, "C": 0.4, "G": 0.4, "T": 0.1}}
```

Terms used throughout this README:

| Term | Meaning | Input dictionary | Log table in the class |
|------------------|------------------|------------------|------------------|
| **Initial probability** | chance the first position is in each state | `init_probs` | `log_init` |
| **Transition probability** | chance of moving from state i to state j at the next position | `trans_probs` | `log_trans` |
| **Emission probability** | chance a state emits a given symbol | `emit_probs` | `log_emit` |
| **Forward value** | chance of seeing the first t symbols and being in state i at position t | (computed) | `forward_table[t-1][i]` (log) |
| **Backward value** | chance of seeing the rest of the symbols (t+1 to T), given state i at position t | (computed) | `backward_table[t-1][i]` (log) |
| **Posterior probability** | chance position t is in state i, given the whole sequence | (computed) | `posterior[t-1][i]` (plain probability) |

### Output and Result interpretation

The full output (log P(x) from both ends, the Forward, Backward, and posterior tables, and the exploration) is printed in the notebook: section 3 (Demonstration) and section 4 (Exploration). It is not repeated here.

**1. The probability of the whole sequence, and why Forward and Backward agree**

Forward and Backward both give log P(x) = -8.6235 for "ATGCAA", which is P(x) ≈ 1.8 × 10⁻⁴. The two values differ by only about 1.8 × 10⁻¹⁵, far below our tolerance of 1e-9 on the log scale. They should agree because both count exactly the same 64 paths, just from opposite ends; the tiny gap is rounding, because they add the same numbers in a different order.

P(x) is hard to read on its own, because every extra symbol makes it smaller, so longer sequences always get smaller probabilities. It becomes useful when comparing two models on the same sequence (the model with the larger P(x) explains the data better), and as a check that Forward and Backward are both correct.

**2. The best single path holds only about a third of the probability**

Viterbi's best path, E E E E E E, has probability ≈ 6.37 × 10⁻⁵, which is 35.4% of P(x). (We computed this share from the notebook's values: Viterbi's log probability, -9.6613, minus log P(x), -8.6235, then undoing the log.) The other 63 paths share the remaining 65%. So even though E E E E E E is the single most likely labeling, it is more likely that the true labeling is some other path. Viterbi reports one answer but says nothing about this uncertainty; Forward counts every path, and the posterior table shows where the uncertainty lies.

**3. What the Forward and Backward tables show**

The Forward values shrink from left to right, because each one is the chance of everything seen so far, and every extra symbol is one more event that has to happen. The Backward values grow from left to right, reaching 1 in the last column, because near the end there is little or nothing left to explain. Neither table is a confidence on its own: a Forward value only uses the symbols before a position, and a Backward value only uses the symbols after it. Each one holds half of the evidence, and only their product, divided by P(x), gives the probability of a state at that position.

**4. The posterior table: Exon everywhere, but with very different confidence**

Exon is the more likely state at every position, which matches the Viterbi path. What the posterior table adds is how confident each call is:

- Positions 1, 2, 5, and 6 (A, T, A, A) are about 84–86% Exon. Exon emits A and T with probability 0.3, compared with 0.1 for Intron, so these symbols are clear evidence for Exon.
- Positions 3 and 4 (G, C) are only about 58% Exon, close to a coin flip. Intron emits G and C with probability 0.4, compared with 0.2 for Exon, so these two symbols on their own favor Intron. They are still labeled Exon because their neighbors are Exon-like symbols, the model starts in Exon more often (0.6), and Exon tends to stay Exon (0.8). A switch into Intron and back out again would cost two transitions.

This is the main reason to prefer posteriors when annotating, for example, exon boundaries. A Viterbi path labels positions 3 and 4 "E" with no warning, while the posterior table says there is about a 42% chance that each of them is Intron. Positions near a possible boundary are exactly where that warning matters.

**5. Why the posterior table is symmetric**

The posterior row reads the same from both ends (0.8639, 0.8359, 0.5806 | 0.5806, 0.8359, 0.8639). This is not a coincidence or a bug. In both states, A and T have the same emission probability, and so do G and C, so as far as the model can tell "ATGCAA" has the pattern "x x y y x x", which reads the same backwards. The initial probabilities (0.6, 0.4) are also the long-run proportions of the transition probabilities (0.6 × 0.2 = 0.4 × 0.3), so the chain of states behaves the same run forwards or backwards. With both of these true, position t and position 7 − t get the same posterior.

**Exploration: posterior table vs. Viterbi**

The project asks whether the most probable state at each position can differ from the Viterbi path. Following the instructor's guidance, we explored this by reading the posterior table directly rather than writing a posterior decoding method. The full output is in the notebook, section 4.

For "ATGCAA", the two agree (all E). For "ACC", they disagree:

- Viterbi path: E E E (probability ≈ 0.00461)
- Highest posterior in each column: E I I (posteriors of I: 0.271, 0.538, 0.597)

Viterbi chooses the single best whole path. The best path that ends in Intron, E I I, has probability ≈ 0.00403, slightly less than E E E, so Viterbi stays in Exon. The posterior table judges each position separately and adds up every path through it. At position 3, for example, it adds all four paths that end in Intron (E E I, E I I, I E I, I I I). With two C's in a row, symbols Intron emits twice as often as Exon, those paths together outweigh the paths that end in Exon, so positions 2 and 3 are each individually more likely to be Intron.

This shows why the posterior table is the end-point and not a path: its labels answer "what is most likely at this position?", which is a different question from "what is the most likely whole path?". Here the posterior labels (E I I) still form a possible path, because every transition in this model has a probability above 0. Whether such labels can ever form a path the model forbids is discussed under Limitations.

### Design: what we reused, what we refactored from Project 08, and what was new

Reused unchanged from Project 08:

-   The code of `__init__()`, `safe_log()`, `_validate()`, and `_convert_to_logs()` stays exactly as it was (only the comments were reworded). Forward and Backward need the same log tables and the same checks on the model.

Moved out of `viterbi()` so other algorithms can use it:

-   The input checks at the top of `viterbi()` (empty sequence, unknown symbol) moved into `_check_sequence()`. Viterbi, Forward, and Backward all need the same checks.
-   Viterbi's left-to-right loop moved into `_sweep_left_to_right()`. Viterbi and Forward are the same loop, except that Viterbi keeps the best way into each cell and Forward adds every way in.

Stayed in `viterbi()`:

-   Viterbi's termination and traceback stay in `viterbi()`. Forward has no arrows to follow.

Written separately:

-   Backward has its own loop. It cannot reuse `_sweep_left_to_right()` because it runs right to left, and the emission probability goes inside each road (the next symbol, in the state being moved into) instead of being added once after combining the roads.

Why we wrote our own log-sum-exp:

-   `scipy.special.logsumexp` already provides a stable log-sum-exp, and using it would be acceptable in practice. We wrote our own (`log_sum_exp()`) because it is only a few lines, it keeps the project to the standard library, and writing it shows how factoring out the largest value prevents underflow.

Validation tolerance:

-   Forward and Backward add the same numbers in a different order, and floating-point addition is not associative, so their results can differ by tiny rounding amounts. We compare them on the log scale with `LOG_TOLERANCE = 1e-9`. The rounding gap we observed on "ATGCAA" is about 1.8 × 10⁻¹⁵, so 1e-9 is much larger than rounding error but much smaller than any real mistake.

### How we handled underflow

Every step of Forward and Backward multiplies probabilities smaller than 1, so on long sequences the numbers fall below the smallest value a computer can store and round to 0.0. In our notebook, plain probabilities on a 1,800-symbol sequence give P(x) = 0.0, while our log version gives log P(x) = -2546.44.

Logs alone were enough for Viterbi, because Viterbi only multiplies and takes a max, and both work directly on logs. Forward and Backward also add probabilities, and a log does not split a sum: log(a + b) is not log a + log b. So we add log values with `log_sum_exp()`: it subtracts the largest value before undoing the logs, so the largest term becomes e⁰ = 1 and the sum can never round to 0. Undoing the logs first would fail: in Python, `math.exp(-1000)` is already 0.0. If every value is -inf, `log_sum_exp()` returns -inf straight away, because otherwise -inf − (-inf) gives `nan`.

We did not use scaling, the other remedy the project describes, because our class already stores every probability as a log.

# Pseudocode

## Stage 1: Set up and check the model (unchanged from Project 08)

```         
   #example input: the four data structures in the Data section
```

1.  Create the model

```         
class HMM:
  def __init__(init_probs, trans_probs, emit_probs):
    #1. Save the three tables inside the model
    save init_probs, trans_probs, emit_probs

    #2. Get the state names from the data, not hard-code them
    # states = ['E', 'I']
    states = list of the keys of init_probs
    # stop if there are no states at all
    if states is empty:
        raise error "init_probs has no states"

    #3. Get the alphabet from the emission probabilities of the first state
    # symbols = ['A', 'C', 'G', 'T']
    symbols = list of the keys of emit_probs[first state]

    #4. Check the inputs before doing anything else (function 3)
    _validate()

    #5. Convert every probability to a log, once, upfront (function 4)
    _convert_to_logs()
```

2.  Safe log

```         
  def safe_log(p):
    #1. log(0) is undefined, so we choose -inf ourselves: an impossible event stays impossible
    if p == 0:
        return -infinity

    #2. Otherwise, the natural log
    return ln(p)
```

3.  Validate

```         
  def _validate():
    #1. The keys must agree across all three dictionaries
    check keys of trans_probs == states
    check keys of emit_probs == states
    check keys of every trans_probs[i] == states
    check keys of every emit_probs[s] == symbols

    #2. Every value must be a real probability
    check every value is between 0 and 1

    #3. Every row must sum to 1, within 1e-6
    check sum(init_probs), each row of trans_probs, and each row of emit_probs

    # if any check fails: raise an error that says which check and which state
```

4.  Convert to logs

```         
  def _convert_to_logs():
    # Initial probabilities: one log per state
    for each state s:
        log_init[s] = safe_log(init_probs[s])

    # Transition probabilities: one log per pair of states (from i, to j)
    for each pair of states i, j:
        log_trans[i][j] = safe_log(trans_probs[i][j])

    # Emission probabilities: one log per state and symbol
    # example: log_emit['I']['C'] = ln(0.4) = -0.9163
    for each state s and each symbol in symbols:
        log_emit[s][symbol] = safe_log(emit_probs[s][symbol])
```

## Stage 2: Shared helpers (new) 

5.  Check the sequence input

```         
  def _check_sequence(sequence):
    #1. No symbols means no columns and no path
    if sequence is empty:
        raise error "empty sequence"

    #2. Every symbol must be one the model knows
    for each symbol in sequence:
        if symbol is not in symbols:
            raise error "unknown symbol"
```
6.  One left-to-right sweep for Viterbi and Forward (reused from project 08, def viterbi() without termination and traceback)

```         
  def _sweep_left_to_right(sequence, mode):
    # mode = "best" for Viterbi (keep the best way in, remember where it came from)
    # mode = "all"  for Forward (add every way in, no arrows)

    #0. Only these two modes make sense
    if mode is not "best" and mode is not "all":
        raise error "unknown mode"

    #1. Set up the 2 tables, one column per symbol
    n = length of sequence
    table = list of n empty dictionaries
    arrow = list of n empty dictionaries

    #2. Initialisation: the first symbol has no previous column, so use the initial probability
    first = sequence[0]
    for each state s:
        # cell score = log initial probability + log emission probability of the first symbol
        # example: table[0]['E'] = ln(0.6) + ln(0.3) = -1.7148 = ln(0.18)
        table[0][s] = log_init[s] + log_emit[s][first]
        # no arrow: nothing comes before the first symbol
        arrow[0][s] = None
        
    #3. Recursion: fill the table column by column, left to right
    for t from 1 to n-1:
        # the symbol for this column
        symbol = sequence[t]
        # fill one cell: state_now at column t
        for each state_now:
            # every way in: score of state_before + log transition probability into state_now
            # example: t = 1, state_now = 'E': [ln 0.18 + ln 0.8, ln 0.04 + ln 0.3] = [-1.9379, -4.4228]
            roads = [table[t-1][state_before] + log_trans[state_before][state_now] for each state_before]

            if mode == "best":
                # Viterbi: keep the best road (strict ">" keeps the first state on a tie, as in Project 08)
                combined, came_from = the largest road and the state_before it came from
            else:
                # Forward: add every road
                # example: log_sum_exp([-1.9379, -4.4228]) = -1.8579 = ln(0.156)
                combined = log_sum_exp(roads)
                # no arrow: every road counts, so there is no single place it came from
                came_from = None

            # cell score = combined roads + log emission probability of this symbol
            # (added once, after combining, because it is the same for every road)
            # example (Forward): t = 1, 'E': -1.8579 + ln(0.3) = -3.0619 = ln(0.0468)
            table[t][state_now] = combined + log_emit[state_now][symbol]
            # remember the arrow (None for Forward)
            arrow[t][state_now] = came_from
            
    #4. Return both tables
    return table, arrow
```
7.  Log-sum-exp (new, shared by Forward and Backward)

```         
  def log_sum_exp(values):
    # adds probabilities that are stored as logs

    #1. Find the largest value
    # example: values = [-1.9379, -4.4228] (ln 0.144 and ln 0.012) -> largest = -1.9379
    largest = max(values)

    #2. If even the largest is -inf, every way is impossible
    # (without this, -inf - (-inf) gives nan, and nan spreads through the whole table)
    if largest == -inf:
        return -inf

    #3. Factor out the largest, so the biggest term is e^0 = 1 and nothing rounds to 0
    # example: -1.9379 + ln(e^0 + e^(-2.4849)) = -1.9379 + ln(1.0833) = -1.8579 = ln(0.156)
    return largest + ln( sum of e^(v - largest) for each v in values )

    # Check: log_sum_exp([ln 0.144, ln 0.012]) -> ln(0.156) = -1.8579
    #        log_sum_exp([-1000, -1001])       -> -999.6867 (not an error)
    #        log_sum_exp([-inf, -inf])         -> -inf (not nan)
```

8.  Viterbi decoding (Project 08's function, now using the shared sweep)

```         
  def viterbi(sequence):
    #1. Check the input (function 5)
    _check_sequence(sequence)

    #2. Fill the score and arrow tables, keeping the best way in (function 6)
    score, arrow = _sweep_left_to_right(sequence, "best")

    #3. Termination and #4. Traceback: unchanged from Project 08
    # (best state in the last column, stop if -inf, follow the arrows back, reverse)

    #5. Return the best path and its log probability
    return path, best_log_prob
```

## Stage 3: Forward

### The Forward formula (from the course primer)

Notation from Rabiner (1989), as used in the course primer and in our Project 08 README.

| Step | Formula |
|------------------------------------|------------------------------------|
| Initialisation | `alpha_1(i) = pi_i * b_i(o_1),  1 <= i <= N` |
| Recursion | `alpha_t(j) = [ sum_i( alpha_(t-1)(i) * a_ij ) ] * b_j(o_t),  2 <= t <= T` |
| Termination | `P(O) = sum_i( alpha_T(i) )` |

Compared with Viterbi, the only change is `sum` where Viterbi has `max`, and there is no `psi` (arrow).

**Symbols** (same as Project 08, plus): `alpha_t(i)` = forward value of state i at position t (`forward_table[t-1][i]`); `P(O)` = probability of the whole sequence (`log_px` stores its log). In logs, `*` becomes `+` and `sum` becomes `log_sum_exp`.

9.  Forward

```         
  def forward(sequence):
    #1. Check the input: call on function 5
    _check_sequence(sequence)

    #2. Fill the forward table: call on function 6
    forward_table, unused_arrows = _sweep_left_to_right(sequence, "all")

    #3. Termination: add up the last column, call on function 7
    n = length of sequence
    # example ("ATGCAA"): log_sum_exp([-8.7697, -10.6179]) = -8.6235 = ln(0.00017984)
    log_px = log_sum_exp(forward_table[n-1][s] for each state s)

    #4. Return the table and the log probability of the whole sequence
    # (log_px = -inf means the sequence is impossible under the model; we return it rather than raise,
    #  because "probability 0" is a real answer to the evaluation question)
    return forward_table, log_px
    
    # Check: "AT" -> P = 0.0532, "ATG" -> P = 0.013408, "ATGCAA" -> P = 0.00017984
```

## Stage 4: Backward

### The Backward formula (from the course primer)

| Step | Formula |
|------------------------------------|------------------------------------|
| Initialisation | `beta_T(i) = 1,  1 <= i <= N` |
| Recursion | `beta_t(i) = sum_j( a_ij * b_j(o_(t+1)) * beta_(t+1)(j) ),  t = T-1, ..., 1` |
| Termination | `P(O) = sum_i( pi_i * b_i(o_1) * beta_1(i) )` |

Note: the project description gives the termination as `P(x) = sum_i( beta_1(i) )`. That leaves out the initial probability and the first emission probability, which `beta_1` does not include (it only covers symbols 2 to T). The complete formula above includes them.

**Symbols:** `beta_t(i)` = backward value of state i at position t (`backward_table[t-1][i]`). In logs, 1 becomes 0, `*` becomes `+`, and `sum` becomes `log_sum_exp`.

10. Backward

```
  def backward(sequence):
    #1. Check the input: call on function 5
    _check_sequence(sequence)

    #2. Set up the table, one column per symbol
    n = length of sequence
    backward_table = list of n empty dictionaries

    #3. Initialisation: after the last symbol nothing is left to explain, ln(1) = 0
    for each state s:
        backward_table[n-1][s] = 0

    #4. Recursion: fill the table column by column, right to left
    for t from n-2 down to 0:
        # the NEXT symbol (the emission belongs to the state we move into)
        next_symbol = sequence[t+1]
        # fill one cell: state_now at column t
        for each state_now:
            # every way out: move to state_next + it emits the next symbol + the rest from there
            # example ("ATGCAA"): t = 4, state_now = 'E', next symbol A:
            #   [ln 0.8 + ln 0.3 + 0, ln 0.2 + ln 0.1 + 0] = [-1.4271, -3.9120]
            roads = [log_trans[state_now][state_next] + log_emit[state_next][next_symbol]
                     + backward_table[t+1][state_next] for each state_next]
            # add every road
            # example: log_sum_exp([-1.4271, -3.9120]) = -1.3471 = ln(0.26)
            backward_table[t][state_now] = log_sum_exp(roads)

    #5. Termination: fold in the initial probability and the first emission, then add
    # (backward_table[0] only covers symbols 2 to n, so these two are still missing)
    first = sequence[0]
    # example ("ATGCAA"): E: ln 0.6 + ln 0.3 + (-7.0549) = -8.7697
    #                     I: ln 0.4 + ln 0.1 + (-7.3991) = -10.6179
    #                     log_sum_exp([-8.7697, -10.6179]) = -8.6235, the same as Forward
    log_px = log_sum_exp(log_init[s] + log_emit[s][first] + backward_table[0][s] for each state s)

    #6. Return the table and the log probability of the whole sequence
    return backward_table, log_px

    # Check: same log_px as Forward for every sequence
    #        "ATG", position 1 -> E = 0.0644, I = 0.0454 (plain probabilities)
```

## Stage 5: Forward-Backward

### The posterior formula (from the course primer)

| Step | Formula |
|------------------------------------|------------------------------------|
| Posterior | `gamma_t(i) = alpha_t(i) * beta_t(i) / P(O)` |

**Symbols:** `gamma_t(i)` = posterior probability that position t is in state i, given the whole sequence (`posterior[t-1][i]`). In logs: `alpha + beta - log P(O)`, then `e^` to turn it back into a plain probability.

11. Forward-Backward

```
  def forward_backward(sequence):
    #1. Fill both tables (functions 9 and 10; each one checks the input)
    forward_table, log_px = forward(sequence)
    backward_table, log_px_back = backward(sequence)

    #2. An impossible sequence has no posterior: dividing by P = 0 would give nan
    # (checked first, because if both values are -inf, comparing them also gives nan)
    if log_px == -inf:
        raise error "sequence is impossible under the model"

    #3. Validation: Forward and Backward compute the same probability from opposite ends
    # (compared on the log scale, within LOG_TOLERANCE, because the additions happen in a different order)
    if |log_px - log_px_back| > LOG_TOLERANCE:
        raise error "forward and backward disagree"

    #4. Posterior: forward x backward / P(x), in logs, then back to a plain probability
    n = length of sequence
    posterior = list of n empty dictionaries
    for t from 0 to n-1:
        for each state s:
            # example ("ATGCAA"): t = 0, 'E': e^(-1.7148 + (-7.0549) - (-8.6235)) = e^(-0.1462) = 0.8639
            posterior[t][s] = e^( forward_table[t][s] + backward_table[t][s] - log_px )

    #5. Return everything, so Project 10 (Baum-Welch) can reuse it without recomputing
    return {"posterior": posterior, "forward": forward_table,
            "backward": backward_table, "log_px": log_px}

    # Check: every column of posterior adds up to 1
    #        "ATGCAA", position 1 -> E = 0.8639, I = 0.1361
    # This table is the end-point: we do not turn it into a decoded path.
```
# Reflection narrative
## What went right:

### Program worked
All 16 Project 09 tests pass, and all 21 Project 08 tests still pass after we moved Viterbi's loop into the shared sweep. Forward and Backward give the same log P(x) for "ATGCAA" (-8.6235), differing by only about 1.8 × 10⁻¹⁵. The code reproduces the answers we worked out by hand: P(x) = 0.0532 for "AT" by listing all four paths, and the full Forward, Backward, and posterior tables for "ATGCAA". It also matches brute force (adding up all 64 paths), and it matches the probability and posteriors given in the course primer for a different model.

### How our code answers the project's design questions and notes
Forward's recursion is the same as Viterbi's except that it adds every way into a cell instead of keeping the best one, so both now call one shared loop, `_sweep_left_to_right()`, with a mode that chooses between the two. Backward keeps its own loop, because it runs right to left and its emission probability sits inside the sum. Every table is a list with one dictionary per position, keyed by state name, so callers never need to know a row order. Our first tests are the hand-computable "AT" example the project asks for. `forward_backward()` returns the posterior table together with the Forward table, the Backward table, and log P(x), so Project 10 can reuse them without recomputing anything. At every position, the posteriors must add up to 1, because every path is in exactly one state there; this uses the Forward table, the Backward table, and P(x) together, so a mistake in any of them breaks it. Forward and Backward each take O(N × K²) time, and their tables use O(N × K) memory. As in Project 08, nothing is hard-coded: the same class runs the Exon/Intron example, the CpG model, the course primer's model with word symbols, and a three-state model.

## Our Limitations and how it could be improved:

The model is the project's example, not one trained on real genes, so "Exon" and "Intron" are labels for two sets of numbers, not biological claims. The posteriors are only as good as those numbers; as the course primer notes, this is the problem Baum-Welch (Project 10) addresses. The example sequence is also only six symbols long, so changing one symbol can shift the posteriors a lot.

Our brute-force check only works on short sequences, because the number of paths doubles with every symbol. For long sequences, we can only check that Forward and Backward agree and that the result is a real number. We store the full Forward and Backward tables, which uses memory that grows with the sequence length times the number of states; we kept them because the posteriors and Baum-Welch need every position, but we did not try a more memory-efficient version. We used logs with log-sum-exp and did not implement scaling, the other remedy the project describes, so we have not compared the two. Viterbi still keeps the first state on a tie without reporting it, as in Project 08. Finally, we did not explore the project's follow-up question of whether the labels chosen from the posterior table can form a path the model forbids; that needs a model with a transition probability of 0, and we have deferred it.

## What we still didn't understand:

### Choosing the validation tolerance:
We compare Forward and Backward with a tolerance of 1e-9 on the log scale. The rounding gap we saw was about 1.8 × 10⁻¹⁵, and a real bug changes log P(x) by far more, so 1e-9 sits between the two. Like our Project 08 tolerances, this was a judgment call, and we're not sure whether there's a standard way to choose it.

### Logs or scaling:
The project page says HMMER3 speeds up its Forward/Backward calculations with a scaling technique, while we used logs. Both avoid underflow, but we don't know when one is preferred over the other in practice.

### Impossible sequences:
`forward()` and `backward()` return -inf for a sequence the model cannot produce, because a probability of 0 is a real answer, while `forward_backward()` raises an error, because the posterior would divide by 0. We're not sure whether a tool should instead raise an error everywhere, as `viterbi()` does.

## Personal Reflection:
Trang Do:
To understand this project, I had Claude tutor me through the example data by hand, the same way we did in Project 08.
At first, I didn't think we needed a shared helper: I saw Forward as a separate algorithm and planned to give it its own loop. Working through the grid by hand showed that the two are the same algorithm except for two things: Viterbi keeps the best road into each box while Forward adds every road, and Forward has no traceback. Since both live in the same class, two copies of that loop would mean fixing every bug twice, so we moved it into one helper, `_sweep_left_to_right()`, with a mode for each. Rerunning all 21 Project 08 tests confirmed that Viterbi still worked.
Backward was more confusing, but I understood it after a few tries. I needed explanations for why it starts at 1, and on paper I forgot to pay for the initial probability and the first letter's emission probability when I reached the first column.
When I compared my notebook with Dianah's initial pseudocode, the only difference was the order of two checks in `forward_backward()`. Her pseudocode first compared Forward and Backward and then checked for an impossible sequence; my code did the impossible check first. Both gave the same results, but with Claude's help I understood why checking first is safer. For an impossible sequence, both totals are -inf, and comparing them gives `nan` ("not a number"). Her order worked because Python treats every comparison with `nan` as False, so a small rewrite of that line could have reported the wrong error. Checking for the impossible sequence first means the code stops before it ever compares two -inf values, so nan never appears. We agreed to keep the impossible check first. 
To be honest, I plan to keep using Claude to help me explore HMMs further. I'm comfortable with the math now: I can fill in the Forward, Backward, and posterior tables by hand. But I'm less sure I could interpret the results on my own. If I were given a different example or applications, I think I would have to study it from the beginning again, which tells me I understand the steps but not yet the bigger picture. Working through more examples, especially ones I haven't seen before, is how I want to close that gap before Project 10.

Dianah Kasemire:
This project built directly on Project 08, which helped because the class, the checks, and the log tables were already in place. Forward was easier to understand than I expected once I realized it was similar to Viterbi, with one main difference: instead of keeping only the best path, it adds all the possible paths into a box. What helped it click was thinking of each forward box as the total of all the paths that end there, then checking it against the paths for "AT" and "ATG" that I had worked out by hand. I also filled in boxes by hand, which helped me see that I was understanding the steps.

Backward was harder for me. I understood it in class, but once I started working, everything became very confusing. At first, I kept mixing it up with Forward. It took me a while to understand that it looks ahead instead of back, starts at 1 because there is nothing left to explain at the end, and uses the emission from the state you move into rather than the one you are currently in. I also made a mistake by multiplying two paths together instead of adding them. Log-sum-exp was also confusing at first because adding probabilities does not work the same way with logs as multiplication does.

Working with Trang was really helpful, as I learnt alot from her, and she caught a few things I had missed like how checking for an impossible sequence first in `forward_backward()` is safer than relying on how nan behaves, which was really helpful for our project. I have a better understanding of what each part of the code does, although I still need to refer back to our notes for a few areas.

# Appendix (AI usage, citations, etc.)

### AI usage
We used Claude (Anthropic, Claude Opus 5.5) to provide guidance and understanding of the algorithm and code, along with what they result mean. We also used Claude to structure our notebook Markdown (the formula section, the symbol list, and the test list). We had also used Claude to review our code and whether it had addressed all of the design requirement given in the assignment. Outside of project 09, we also had used it provide detailed explanation of what we might not understand fully in the provided reading "A primer on HMMs: From one picture to five algorithms. We also had it help with citation. 

### Citations
-   Durbin, R., Eddy, S. R., Krogh, A., & Mitchison, G. (1998). *Biological sequence analysis: Probabilistic models of proteins and nucleic acids.* Cambridge University Press. <https://doi.org/10.1017/CBO9780511790492>
-   Rabiner, L. R. (1989). A tutorial on hidden Markov models and selected applications in speech recognition. *Proceedings of the IEEE, 77*(2), 257–286. <https://doi.org/10.1109/5.18626>
-   *A primer on HMMs: From one picture to five algorithms.* BINF6250 Algorithmic Foundations in Bioinformatics course material, Fall 2026.
-   *Project 09: Forward, Backward, and Forward-Backward.* BINF6250 project description, Fall 2026.
-   Kasemire, D., & Do, T. (2026). *Project 08: The Viterbi algorithm for hidden Markov models.* BINF6250 group project, which this project extends.
