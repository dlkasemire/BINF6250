
```
def read_fasta(path):
    for each line in the file:
        if line starts with ">": start a new record, name = rest of line
        else: add line (uppercase) to the current sequence
    if no records: raise error "no sequences found"
    return records

def classify_columns(records):
    check all sequences have the same length, else raise error
    match_count = 0
    for each column:
        gaps = number of "-" in this column
        if gaps < number_of_sequences / 2:            # assignment's rule
            match_count += 1
            column.type = "match", column.state = "M" + match_count
        else:
            column.type = "insert", column.state = "I" + match_count
    L = match_count
    return columns, L
```

```
def build_states(L):
    states = [M0, I0]
    for k from 1 to L:
        add M_k, I_k, D_k
    add M_(L+1)                                       # End
    return states                                     # 3L + 3 states

def allowed_next(state, L):
    if state is M_(L+1): return []                    # End: no moves out
    k = the number in the state's name
    moves = [M_(k+1), I_k]
    if k + 1 <= L: add D_(k+1)                        # no D after the last column
    return moves

def predecessors(state, states, L):                   # NEW: needed for Step 4
    return every state p where state is in allowed_next(p, L)
```

