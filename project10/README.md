# Introduction

This project extends our Project 09 `HMM` class with the **Baum-Welch algorithm**. In Projects 08 and 09 the model's probabilities were given to us and treated as correct; we used them to find the hidden states. In Project 10 the probabilities are only a rough guess, and the program has to **learn** better ones from sequences that have no state labels. This is Rabiner's (1989) learning problem. Baum-Welch is a special case of expectation-maximization (EM) (Baum et al., 1970; Dempster et al., 1977).

With labelled data, training is counting: count every start, move, and emission, then divide by the row totals. Without labels we cannot count, because we don't know the path. Baum-Welch replaces each count with its *expected* value under the current model, then counts and divides as usual, and repeats.

Our program does this in four stages, following the project description:

1.  Initialization: start from a guess, and choose the stopping rule and the pseudocount.
2.  Expectation step (E): run Project 09's `forward_backward()` on every sequence, turn the result into expected counts, and add (pool) the counts from all the sequences together.
3.  Maximization step (M): add the pseudocount, divide by row totals, and build a new model.
4.  Iteration and convergence: repeat E and M, logging every iteration, until the gain in the score is below a tolerance or a maximum number of iterations is reached.

# Documentation and Results

### Requirements

-   Python 3.14
-   Jupyter Notebook
-   `math`, `itertools`, `random` (standard library)
-   `matplotlib` (only for the log-likelihood plot)

### Usage

Example call:

```         
model = BaumWelchHMM(init_probs, trans_probs, emit_probs)     # the starting guess
trained, history = model.baum_welch(obs, max_iter=1000, tol=1e-6, r=0.1)
trained.trans_probs            # the learned transition probabilities
history[-1]["log_px"]          # log P(all training sequences) under the trained model
history[-1]["score"]           # the score the loop watches (log P plus the pseudocount term)
trained.stop_reason            # why the loop stopped
trained.viterbi(obs[0])        # Project 08 still works on the learned model
```

### Project structure

```         
project10/
├── project10.ipynb
├── README.md
```

### Data

There is no data file. We used the four example data structures from the project description:

```         
obs = ["GGCACTGAA", "ATGCAATGC", "AATGCCTGA"]
init_probs  = {"H": 0.5, "L": 0.5}        # H = High GC content, L = Low GC content
trans_probs = {"H": {"H": 0.6, "L": 0.4}, "L": {"H": 0.3, "L": 0.7}}
emit_probs  = {"H": {"A": 0.2, "C": 0.3, "G": 0.3, "T": 0.2},
               "L": {"A": 0.3, "C": 0.2, "G": 0.2, "T": 0.3}}
```

Here the three probability tables are the **starting guess**, not the answer. The sequences have no state labels: nobody tells us which state produced each letter.

### Output and Result interpretation

The full output is printed in the notebook, sections 4 and 5. The main points:

**1. Training made the model fit better, and the score never went down**

log P(data) rose from -37.4574 (the guess) to -34.1594 (trained), so the trained model makes the three sequences about 27 times more likely. The loop would have stopped with an error if the score had ever fallen, and it didn't, as EM guarantees (Dempster et al., 1977). Training stopped at round 167, when the gain dropped below our tolerance of 1e-6.

**2. The learned states are not "high GC" and "low GC"**

The trained model split the letters into two groups instead:

-   H mostly makes C (0.38) and T (0.45)
-   L mostly makes A (0.45) and G (0.42)

C and T are pyrimidines; A and G are purines. H now has less G + C than L (0.40 vs 0.54), so the names from the guess no longer mean anything. The model also switches state far more than it stays (H-\>L 0.87, L-\>H 0.65), because in our three sequences purines and pyrimidines alternate often (15 of 24 neighbouring pairs switch). With only 27 letters, this is the pattern that best fits this data, not a claim about real DNA.

Two probabilities ended up close to 0 (H makes G 0.014, L makes T 0.011). The pseudocount kept them from becoming exactly 0.

**3. Viterbi labels mostly follow the letters**

Using the trained model, Viterbi labels most A and G as L, and most C and T as H. The two exceptions are in the middle of three same-type letters in a row (G A A and C C T). Because the model rarely stays in the same state, it switches there anyway. So the labels depend on the transitions, not just the letters.

**4. Parameter recovery worked** im working on this part in the real code so idk this is an assumption 

### Design: what we reused and what was new

### How we handled underflow

# Pseudocode

Functions before this part are unchanged from Project 09. Every example uses the assignment's data: the three sequences and the H/L starting guess. The E-step examples follow the first sequence, "GGCACTGAA". The M-step examples use all three sequences pooled, with pseudocount 0.1.

## Stage 1: Initialization

```         
   # example input: the four data structures in the Data section
   # obs = ["GGCACTGAA", "ATGCAATGC", "AATGCCTGA"]
   # states = ['H', 'L'], symbols = ['A', 'C', 'G', 'T']
```

Start from an initial guess

```         
class BaumWelchHMM(HMM):          # child of the Project 09 class; reuses its __init__()

  #   example guess:
  #   init  H 0.5, L 0.5
  #   trans H->H 0.6, H->L 0.4, L->H 0.3, L->L 0.7
  #   emit  H: A 0.2, C 0.3, G 0.3, T 0.2     L: A 0.3, C 0.2, G 0.2, T 0.3
```

Set up the convergence criteria and the pseudocount

```         
  # settings, chosen once at the top of the notebook
  TOL = 1e-6          # stop when one iteration gains less than this
  MAX_ITER = 1000     # safety cap: never loop forever
  PSEUDOCOUNT = 0.1   # r: extra count added to every box before dividing
                      # r = 0 -> on our data, H emits G and L emits C and T become exactly 0,
                      #          and a 0 can never come back
                      # r = 1 -> 1 extra count per box drowns 27 letters of data,
                      #          and the two states become almost identical
```

## Stage 2: Expectation step (E)

```         
  def expected_counts(sequence):

    #1. Call Project 09 to get the forward table, backward table, and posterior table
    # example ("GGCACTGAA"): gamma[0]['H'] = 0.64, gamma[0]['L'] = 0.36
    #                        (posteriors at position 1, G), log_px = -12.4838
    result = forward_backward(sequence)
    f      = result["forward"]      # log forward table
    b      = result["backward"]     # log backward table
    gamma  = result["posterior"]    # gamma[t][k] = chance position t is in state k
    log_px = result["log_px"]       # log P(x) under the CURRENT model

    #2. Expected START counts: the posterior of each state at position 1
    # example ("GGCACTGAA"): start['H'] = 0.64, start['L'] = 0.36
    for each state k:
        start[k] = gamma[0][k]

    #3. Expected EMISSION counts: each position splits ONE count between the states
    # For each symbol, add up the state's posteriors at the positions with that symbol:
    #   H emits G = 0.6356 + 0.6036 + 0.4698 = 1.7090 (positions 1, 2, 7)
    # after all 9 letters: H: A 1.04, C 1.04, G 1.71, T 0.37
    #                      L: A 1.96, C 0.96, G 1.29, T 0.63     (total 9, one per letter)
    emit[k][x] = 0 for every state k and symbol x
    for t from 0 to n-1:
        for each state k:
            emit[k][sequence[t]] += gamma[t][k]

    #4. Expected TRANSITION counts: each neighbouring pair splits ONE move between all (k, l)
    # xi_t(k, l) = f_k(t) * a_kl * e_l(x_(t+1)) * b_l(t+1) / P(x)
    # check: for each pair, the moves out of state k add up to k's posterior there.
    #   At positions 1 -> 2: H->H + H->L = 0.64, L->H + L->L = 0.36, all 4 add up to 1
    # example: positions 1 -> 2 (G -> G):
    #   H->H = fw(H, position 1) * trans_probs(H->H) * emit_probs(H, G) * bw(H, position 2) / P(x)
    #        = 0.15 * 0.6 * 0.3 * 6.35007e-5 / 3.78744e-6 = 0.45
    # all 8 pairs added up: H->H 2.30, H->L 1.55, L->H 1.23, L->L 2.92   (total 8)
    
    trans[k][l] = 0 for every pair of states
    for t from 0 to n-2:                # stop at n-2: the last letter has no next letter to move to
        next_symbol = sequence[t+1]
        for each state k:
            for each state l:
                # in logs: * becomes +, / becomes -
                log_xi = f[t][k] + log_trans[k][l] + log_emit[l][next_symbol]
                         + b[t+1][l] - log_px
                trans[k][l] += e^(log_xi)

    #5. Return the counts and the score of the current model
    return {"start": start, "trans": trans, "emit": emit, "log_px": log_px}

    # for GGCACTGAA it returns:
    # {
    #   "start":  {"H": 0.6356, "L": 0.3644},                                   # from part #2
    #   "trans":  {"H": {"H": 2.2995, "L": 1.5493},
    #              "L": {"H": 1.2271, "L": 2.9240}},                            # from part #4
    #   "emit":   {"H": {"A": 1.0380, "C": 1.0411, "G": 1.7090, "T": 0.3743},
    #              "L": {"A": 1.9621, "C": 0.9589, "G": 1.2910, "T": 0.6257}},  # from part #3
    #   "log_px": -12.4838                                    # from part #1 (a number, not a dict)
    # }
    # Check: starts add to 1, emissions to 9, moves to 8
```

```         
  def pooled_counts(sequences):
    # Runs the E-step on each sequence, then adds all their counts together,
    # so the M-step learns from all the sequences at once.

    #1. Start every total at 0
    total start, trans, emit = 0 in every box;  total log_px = 0

    #2. Run the E-step on EACH sequence separately, then ADD its counts into the totals
    for each sequence:
        counts = expected_counts(sequence)     # one sequence's counts
        add counts["start"], counts["trans"], counts["emit"] into the totals

        #3. Add the log-likelihoods: the sequences are independent, so their
        #   probabilities multiply, and in logs multiplying becomes adding
        total log_px += counts["log_px"]

    return the totals

    # for the 3 sequences under the starting guess it returns (same shape as expected_counts):
    # {
    #   "start":  {"H": 1.38, "L": 1.62},
    #   "trans":  {"H": {"H": 6.40, "L": 4.25}, "L": {"H": 4.08, "L": 9.27}},
    #   "emit":   {"H": {"A": 3.09, "C": 3.21, "G": 3.76, "T": 1.80},
    #              "L": {"A": 5.91, "C": 2.79, "G": 3.24, "T": 3.20}},
    #   "log_px": -37.4574                    (a number, not a dict)
    # }
    # Check: starts add to 3 (one per sequence), moves to 24 (8 per sequence),
    #        emissions to 27 (9 per sequence)
```

## Stage 3: Maximization step (M)

```         
  def _normalize(row, r):
    # Turns ONE row of the pooled counts into ONE row of probabilities that adds up to 1.
    # Called by m_step(). Example: {"H": 1.38, "L": 1.62} goes in,
    #                              {"H": 0.464, "L": 0.536} comes out (into new_init)

    #1. Add the pseudocount to every box
    padded[key] = row[key] + r for every key

    #2. Add up the row (with r > 0 the total is never 0; we always use r = 0.1)
    total = sum of padded

    #3. Divide each box by the total
    return padded[key] / total for every key

    # returns a dict with the same keys as row, each value now a probability; the row adds up to 1
```

```         
  def m_step(pooled, r):
    # pooled = the return value of pooled_counts() (all sequences added together)
    # Sends each row of pooled counts through _normalize(), then builds the new model.

    #1. Start probabilities: which state does a sequence start in?
    new_init = _normalize(pooled["start"], r)

    #2. Transition probabilities: from state k, where does it go next? (one row per state k)
    for each state k:
        new_trans[k] = _normalize(pooled["trans"][k], r)

    #3. Emission probabilities: in state k, which letter does it make? (one row per state k)
    for each state k:
        new_emit[k] = _normalize(pooled["emit"][k], r)

    #4. Build a NEW model from the new probabilities
    #   (its __init__ re-runs _validate() and rebuilds the log tables)
    return BaumWelchHMM(new_init, new_trans, new_emit)

    # returns the round-1 model:
    #   init   H 0.464, L 0.536
    #   trans  H->H 0.599, H->L 0.401, L->H 0.308, L->L 0.692
    #   emit   H: A 0.260, C 0.270, G 0.314, T 0.155
    #          L: A 0.387, C 0.186, G 0.215, T 0.212
```

## Stage 4: Iteration and convergence

```         
  def objective(log_px_total, r):
    # One score for a model on all the training sequences. Higher is better.
    # log_px_total = pooled["log_px"] (the sequences' log P(x) added together)

    #1. No pseudocount: the score is just log P(data)
    if r == 0:
        return log_px_total

    #2. With a pseudocount
    # log_px_total = pooled["log_px"] from pooled_counts() run with THIS model
    # the logs     = THIS model's own probabilities (round 0: the starting guess)
    # example (the starting guess): score = -37.4574 + 0.1 × (-15.6277 aka sum of log of 14 starting probs) = -39.0201
    return log_px_total + r * (sum of every log_init, log_trans, log_emit)
```

```         
  def baum_welch(sequences, max_iter, tol, r):
    # Repeats E-step and M-step until the score stops improving.

    #1. One string = one sequence (not 9 letters); an empty list is an error
    if sequences is a single string: sequences = [sequences]
    if sequences is empty: raise error "no training sequences"

    #2. Round 0: the current model is the starting guess; count and score it
    # example: log P = -37.4574, score = -39.0201
    model  = the starting guess (this model)
    pooled = model.pooled_counts(sequences)
    score  = model.objective(pooled["log_px"], r)
    history = [{round 0, log P, score}]
    stop_reason = "reached max_iter"         # replaced below if the loop stops early

    #3. Repeat
    for round from 1 to max_iter:

        # M-step: pooled counts -> new model
        new_model = model.m_step(pooled, r)

        # E-step with the new model: new pooled counts, and the new model's log P
        # example (round 1): log P = -36.8098
        new_pooled = new_model.pooled_counts(sequences)

        # Score the new model
        # example (round 1): score = -38.3856
        new_score = new_model.objective(new_pooled["log_px"], r)

        # How much better?
        # example (round 1): -38.3856 - (-39.0201)
        gain = new_score - score
        
        # Record this round (for the table and plot in the notebook)
        history.append({round, new log P, new score, gain})

        # EM can never lower the score: a drop bigger than rounding noise
        # (LOG_TOLERANCE = 1e-9) means a bug
        if gain < -LOG_TOLERANCE:
            raise error "score fell: this should be impossible"

        # The new model becomes the current model (the next round starts from it)
        model, pooled, score = new_model, new_pooled, new_score

        # Stop when the improvement is below the tolerance
        if gain < tol:
            stop_reason = "gain below tol"
            break

    #4. Return the trained model and the record of every round
    model.stop_reason = stop_reason
    return model, history
    
    # Check: the score never goes down, in any round
```

# Reflection narrative

## What went right:

### Program worked

### How our code answers the project's questions and design questions

## Our Limitations and how it could be improved:

-   The example data is only 27 letters, so the learned model mostly reflects those letters, not GC content in general.
-   Recovery was tested with one true model, one sample size, and one random seed, so we cannot say how the error changes with more data or a different model.
-   We did not test on held-out data, which is the usual way to detect overfitting.
-   One pseudocount value is used for every row; real tools often use different priors for different parts of the model.

## What we still didn't understand:

how to choose the pseudocount in a principled way; how to choose the number of states when it is not given; whether the parameter change or the likelihood change is the better stopping rule in practice.

## Personal Reflection:

# Appendix (AI usage, citations, etc.)

### AI usage

### Citations
