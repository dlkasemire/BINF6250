"""
HMM.py: provided HMM code base, extended for Project 11 (profile HMMs).

How this file is organised
==========================
PART 0  Imports and print helpers                      (provided)
PART 1  BaseHMM: store and check the model             (provided)
          1a. Create the model          __init__
          1b. Random starting numbers   _initialize_random
          1c. Checks on every table     property setters
          1d. Print and compare         __str__, __eq__
PART 2  HMM: the algorithms                            (provided)
          2a. Forward                   forward
          2b. Backward                  backward
          2c. Forward-Backward          forward_backward
          2d. Viterbi                   viterbi
          2e. Baum-Welch                baum_welch
PART 3  Profile HMM                                    (our work, Project 11)
          Stage 1. Read the MSA and classify columns     DONE
          Stage 2. Build the states and allowed moves    DONE
          Stage 3. Label each sequence with its path     DONE
          Stage 4. Count letters  -> emit_probs          DONE
          Stage 5. Count moves    -> trans_probs         DONE
          ProfileHMM class (Stages 1-5 together)         DONE
          Stage 6. Forward / Viterbi with silent states  DONE
          Stage 7. Log-odds score and threshold          DONE
PART 4  Run this file directly to see a printout

The code in PARTS 0-2 is exactly as provided; only comments were added.
Comments that start with "NOTE (Project 11)" mark places that will not
work for a profile HMM as written.
"""


# PART 0: Imports and print helpers (provided)

import numpy as np            # Workhorse
import numpy.random as nr     # Setting up random distributions
import pandas as pd           # Simple convergence checks
from itertools import product # For robust iteration
from copy import deepcopy     # For convergence checking
from array import array       # Faster base Python iteration

try:
    # Special Json library that isn't only more efficient,
    # but also allows for setting floating point precision on print
    import ujson as json

    def to_json(data, precision = 2):
        """Wrapper function to output dict to json with specific floating-point
        precision.

        Args:
            data (dict): some HMM probability matrix
            precision (int): Setting for floating-point precision (default: 2)

        Returns:
            (json): JSON representation of the dictionary
        """
        return json.dumps(data, indent = 4, double_precision = precision)

except ImportError:
    import json

    def to_json(data, precision = 2):
        """Wrapper function to output dict to json with specific floating-point
        precision.

        Note: Since the base `json.dumps` doesn't provide double_precision,
        this goes through an extra encoder step to handle the floats

        Args:
            data (dict): some HMM probability matrix
            precision (int): Setting for floating-point precision (default: 2)

        Returns:
            (json): JSON representation of the dictionary
        """
        out_json = json.dumps(data)
        loaded_json = json.loads(out_json, parse_float=lambda o: f'{float(o):.2g}')
        return json.dumps(loaded_json, sort_keys = True, indent = 4)

# Gil-ify
np.set_printoptions(precision = 2)
pd.set_option('display.precision', 2)


# PART 1: BaseHMM: store and check the model (provided)

class BaseHMM(object):
    """Base class for HMM objects

    Class for holding HMM parameters and to allow for implementation of
    functions associated with HMMs

    Attributes:
        alphabet (str): The emissions used in the HMM (default: 'ACGT')
        hidden_states (str): The hidden states within the HMM (default: None)
        init_probs (dict of floats): β probabilities for initial steps (default: None)
        trans_probs (dict of dict of floats): Transition probabilities from one state to another given a state (default: None)
        emit_probs (dict of dict of floats): Emission probabilities of a letter given a state (default: None)
    """

    __all__ = ['alphabet', 'hidden_states', 'emit_probs', 'trans_probs', 'init_probs']

    # 1a. Create the model

    def __init__(self, alphabet = "ACGT", hidden_states = None, init_probs = None,
                 trans_probs = None, emit_probs = None, seed = None, precision = 2, tolerance = 1e-10):
        """Instantiate the HMM

        Args:
            alphabet (str): The emissions used in the HMM (default: 'ACGT')
            hidden_states (str): The hidden states within the HMM (default: None)
            init_probs (dict of floats): β probabilities for initial steps (default: None)
            trans_probs (dict of dict of floats): Transition probabilities from one state to another given a state (default: None)
            emit_probs (dict of dict of floats): Emission probabilities of a letter given a state (default: None)
            seed (int): To set the random seed for numpy (default: None)
            precision (int): Floating-point precision (default: 2)
            tolerance (number): The acceptable tolerance between baum-welch iteration to determine if convergence has occured (default: 1e-10)
        """

        # Floating point precision
        self._precision = precision

        # For convergence checking
        self._tolerance = tolerance

        # Need at least the hidden states to initialize
        if hidden_states is None:
            raise ValueError('Hidden states must be provided')
        self.hidden_states = hidden_states
        self.alphabet = alphabet

        # Cursory initialization that allows users to set some prior
        self.init_probs = init_probs
        self.trans_probs = trans_probs
        self.emit_probs = emit_probs

        # If the user doesn't provide any probabilities, randomize some stuff
        self._initialize_random(seed)

    # 1b. Random starting numbers (only fills tables you did NOT provide)

    def _initialize_random(self, seed):
        """[PRIVATE] Used to completely initialize the HMM if any probability matrices
        provided. Will not overwrite given probabilities.

        Args:
            seed (int): To set the random seed for numpy
        """
        nr.seed(seed)
        if self.init_probs is None:

            # These aliases help keep line width down during the iteration and allows
            # for simple dictionary comprehension
            states = self.hidden_states
            i_probs = nr.dirichlet(np.ones(len(self.hidden_states)))

            # Make a dictionary of floats (that sum up to 1) for all states in the HMM
            init = {state: np.float64(i_prob) for state, i_prob in zip(states, i_probs)}
            self.init_probs = init

        if self.trans_probs is None:

            # These aliases help keep line width down during the iteration and allows
            # for simple dictionary comprehension
            states = product(self.hidden_states, self.hidden_states)
            t_probs = np.nditer(nr.dirichlet(np.ones(len(self.hidden_states)), size=len(self.hidden_states)))

            # Make a dictionary for each state that contains a dictionary of floats
            # that sum to 1 and represent each of the states used in the HMM
            trans = {}
            for (state, next_state), t_prob in zip(states, t_probs):
                trans.setdefault(state, {}).update({next_state: np.float64(t_prob)})
            self.trans_probs = trans

        if self.emit_probs is None:

            # These aliases help keep line width down during the iteration and allows
            # for simple dictionary comprehension
            states_letters = product(self.hidden_states, self.alphabet)
            e_probs = np.nditer(nr.dirichlet(np.ones(len(self.alphabet)), size=len(self.hidden_states)))

            # Make a dictionary for each state that contains a dictionary of floats
            # that sum to 1 and represent each of the emissions used in the HMM
            emit = {}
            for (state, letter), e_prob in zip(states_letters, e_probs):
                emit.setdefault(state, {}).update({letter: np.float64(e_prob)})
            self.emit_probs = emit

    # 1c. Checks on every table (each "setter" runs when you assign a table)

    # All the `@property` and `@''.setter` methods are doing are allowing
    # for isolation and encapsulation of the internal datasets

    @property
    def init_probs(self):
        return self._initial

    @init_probs.setter
    def init_probs(self, init_probs):
        if init_probs is None:
            self._initial = None
        elif isinstance(init_probs, dict):
            if len(init_probs) != len(self.hidden_states):
                raise ValueError('Initial probabilites must be the length of the number of hidden states')
            if not np.isclose(sum(init_probs.values()), 1):
                raise ValueError('Initial probabilites must sum to 1')
            self._initial = init_probs
        else:
            raise SyntaxError('Initial probabilities must be None or a dictionary')

    @property
    def trans_probs(self):
        return self._transition

    # NOTE (Project 11): requires a FULL square table (every state lists every
    # state). A profile HMM only allows a few moves per state, so forbidden
    # moves would have to be written in as 0.0 to pass this check.
    @trans_probs.setter
    def trans_probs(self, trans_probs):
        if trans_probs is None:
            self._transition = None
        elif isinstance(trans_probs, dict):
            if len(trans_probs) != len(self.hidden_states):
                raise ValueError('Transition probabilites must be a square matrix')
            if len(trans_probs[self.hidden_states[0]]) != len(self.hidden_states):
                raise ValueError('Transition probabilites must be a square matrix')
            if not np.allclose([sum(trans_probs[state].values()) for state in self.hidden_states], 1):
                raise ValueError('Transition probabilites must sum to 1 along a given axis')
            self._transition = trans_probs
        else:
            raise SyntaxError('Transition probabilities must be None or a dictionary')

    @property
    def emit_probs(self):
        return self._emission

    # NOTE (Project 11): every state's emission row must sum to 1. Silent
    # states (D, Begin, End) emit nothing, so they fail this check.
    @emit_probs.setter
    def emit_probs(self, emit_probs):
        if emit_probs is None:
            self._emission = None
        elif isinstance(emit_probs, dict):
            if len(emit_probs) != len(self.hidden_states):
                raise ValueError('Emission probabilites must be length of hidden states by length of alphabet')
            if len(emit_probs[self.hidden_states[0]]) != len(self.alphabet):
                raise ValueError('Emission probabilites must be length of hidden states by length of alphabet')
            emit = pd.DataFrame.from_dict(emit_probs).T
            emit.columns = list(self.alphabet)
            if not np.allclose([sum(emit_probs[state].values()) for state in self.hidden_states], 1):
                raise ValueError('Emission probabilites must sum to 1 along a given axis')
            self._emission = emit_probs
        else:
            raise SyntaxError('Emission probabilities must be None or a dictionary')

    @property
    def hidden_states(self):
        return self._hidden_states

    # NOTE (Project 11): a list is joined into ONE string, so
    # ["M1", "I1", "D1"] becomes "M1I1D1", and looping over it gives
    # 'M', '1', 'I', '1', ... Multi-character state names break here.
    @hidden_states.setter
    def hidden_states(self, hidden_states):
        if isinstance(hidden_states, str):
            self._hidden_states = hidden_states
        elif isinstance(hidden_states, (tuple, list)):
            self._hidden_states = ''.join(hidden_states)

    @property
    def alphabet(self):
        return self._alph

    @alphabet.setter
    def alphabet(self, alphabet):
        if isinstance(alphabet, str):
            self._alph = alphabet
        elif isinstance(alphabet, (tuple, list)):
            self._alph = ''.join(alphabet)

    # 1d. Print and compare

    def __str__(self):
        out_text = [f'Alphabet: {self.alphabet}',
                    f'Hidden States: {self.hidden_states}',
                    f'Initial Probabilities: {to_json(self.init_probs, self._precision)}',
                    f'Transition Probabilities: {to_json(self.trans_probs, self._precision)}',
                    f'Emission Probabilities: {to_json(self.emit_probs, self._precision)}']
        return '\n'.join(out_text)

    @classmethod
    def __dir__(cls):
        return cls.__all__

    def __eq__(self, other):
        """Solely used by the `baum_welch` function to check for convergence"""
        if np.allclose(pd.Series(self.init_probs), pd.Series(other.init_probs), atol=self._tolerance):
            if np.allclose(pd.DataFrame(self.trans_probs), pd.DataFrame(other.trans_probs), atol=self._tolerance):
                if np.allclose(pd.DataFrame(self.emit_probs), pd.DataFrame(other.emit_probs), atol=self._tolerance):
                    return True
        return False

# PART 2: HMM: the algorithms (provided)

class HMM(BaseHMM):
    """Main class for HMM objects

    Class for holding HMM parameters and to allow for implementation of
    functions associated with HMMs

    Attributes:
        alphabet (str): The emissions used in the HMM (default: 'ACGT')
        hidden_states (str): The hidden states within the HMM (default: None)
        init_probs (dict of floats): β probabilities for initial steps (default: None)
        trans_probs (dict of dict of floats): Transition probabilities from one state to another given a state (default: None)
        emit_probs (dict of dict of floats): Emission probabilities of a letter given a state (default: None)
    """

    __all__ = ['alphabet', 'hidden_states', 'emit_probs', 'trans_probs', 'init_probs',
               'viterbi','forward', 'backward', 'forward_backward', 'baum_welch']

    @classmethod
    def __dir__(cls):
        return cls.__all__

    # 2a. Forward: P(sequence), adding up every path

    # NOTE (Project 11): every state emits one letter at every position
    # (no silent states), plain probabilities (no logs, so long sequences can
    # underflow to 0), and the finish adds up the last column (no End state).
    def forward(self, sequence):
        """ The forward algorithm for calculating probability of sequence given HMM

        Args:
            sequence (str): a valid set of emissions from the HMM

        Returns:
            forward_prob (float): probability of the the sequence using the forward algorithm
            forward (dict of array of float): the forward matrix of the probabilities of given bases at given positions and given states
        """
        # Initialize the lattice. I am using an array here because it is more
        # performant in iteration and has a smaller footprint than mutliple dictionaries
        forward = {state: array('d', [0] * len(sequence)) for state in self.hidden_states}

        # Since the forward algorithm starts at the beginning, use the first emission
        # and initial state probabilities to fill in the first column
        for state in self.hidden_states:
            forward[state][0] = self.init_probs[state] * self.emit_probs[state][sequence[0]]

        # This is where things get interesting: by taking the cartesian product of the
        # index position (along the sequence, starting from 1 since 0 is already filled in) and
        # The hidden states, we can condense a nested for-loop into a single line.
        for seq_idx, next_state in product(range(1, len(sequence)), self.hidden_states):

            # Since the forward algorithm just takes the sum across states from a given state, we need
            # to tease each of the states out.
            # Furthermore, this is always using the data that has already been calculated from the left.
            for curr_state in self.hidden_states:
                forward[next_state][seq_idx] += forward[curr_state][seq_idx - 1] * self.trans_probs[curr_state][next_state]

            # Now that we have our positional sum, we use the emission probability for that state to update
            forward[next_state][seq_idx] = (self.emit_probs[next_state][sequence[seq_idx]]
                                          * forward[next_state][seq_idx])

        # When all is done, the final probability of the sequence (based on the forward algorithm),
        # is the sum across both states at the end
        forward_prob = sum(forward[state][-1] for state in self.hidden_states)
        return forward_prob, forward

    # 2b. Backward: same probability, from the other end

    # NOTE (Project 11): same assumptions as forward (every state emits, no logs).
    def backward(self, sequence):
        """ The backward algorithm for calculating probability of sequence given HMM

        Args:
            sequence (str): a valid set of emissions from the HMM

        Returns:
            backward_prob (float): probability of the the sequence using the backward algorithm
            backward (dict of array of float): the backward matrix of the probabilities of given bases at given positions and given states
        """
        # Initialize the lattice. I am using an array here because it is more
        # performant in iteration and has a smaller footprint than mutliple dictionaries
        backward = {state: array('d', [0] * len(sequence)) for state in self.hidden_states}

        # The backward algorithm starts at the end. Make that 1 and work from there
        for state in self.hidden_states:
            backward[state][-1] = 1

        # Like the forward algorithm: by taking the cartesian product of the
        # index position (along the sequence starting from the end since) and
        # The hidden states, we can condense a nested for-loop into a single line.
        rev_seq = range(len(sequence) - 1, 0, -1)
        for seq_idx, last_state in product(rev_seq, self.hidden_states):

            # Since the forward algorithm just takes the sum across states from a given state, we need
            # to tease each of the states out
            # Furthermore, this is always using the data that has already been calculated from the right.
            for curr_state in self.hidden_states:
                backward[last_state][seq_idx-1] += backward[curr_state][seq_idx] * self.trans_probs[last_state][curr_state] * self.emit_probs[curr_state][sequence[seq_idx]]

        # When all is done, the final probability of the sequence (based on the backward algorithm),
        # is the sum across both states at the start (relative to left-to-right)
        backward_prob = sum(backward[state][0]*self.init_probs[state] * self.emit_probs[state][sequence[0]] for state in self.hidden_states)
        return backward_prob, backward

    # 2c. Forward-Backward: chance of each state at each position

    def forward_backward(self, sequence):
        """ The forward-backward algorithm for calculating marginal posteriors given HMM

        Args:
            sequence (list): a list of valid emissions from the HMM

        Returns:
            posterior (list of dicts): all posteriors as a list
        """
        #Calculate forward and backward matrices
        Pf, f_matrix = self.forward(sequence)
        Pb, b_matrix = self.backward(sequence)

        # Generally speaking, most will only use either the forward or the backward
        # probability of the sequence...not both. However, these two probabilities
        # should be nearly the identical and I like being conservative. So I use the
        # average and everybody is included.
        P = (Pf + Pb)/2

        # Initialize the lattice. I am using an array here because it is more
        # performant in iteration and has a smaller footprint than mutliple dictionaries
        posterior = {state: array('d', [0] * len(sequence)) for state in self.hidden_states}

        # By using the cartesian product of the range of the sequence length and
        # the hidden states, I can condense a nested for-loop to a singe line
        for i, state in product(range(len(sequence)), self.hidden_states):
            posterior[state][i] = f_matrix[state][i] * b_matrix[state][i] / P
        return posterior

    # 2d. Viterbi: the single best path (log base 10)

    # NOTE (Project 11): every state emits; and the path is built by adding
    # state names onto one string (tb += prev_origin), so multi-character
    # names like "M1" come back glued together.
    def viterbi(self, sequence):
        """ The viterbi algorithm for decoding a string using a HMM

        Args:
            sequence (str): a list of valid emissions from the HMM

        Returns:
            result (str): optimal path through HMM given the model parameters
                           using the Viterbi algorithm
        """
        def update_probs(base, previous):
            """Nested function used to keep track of the current probabilities and update the next

            Args:
                base (str): the current emission
                previous (dict of float): previous position's probabilities

            Returns:
                next_prob (dict of float): Next position's probabilities
                tb (dict of str): The traceback from current to previous origin
            """
            curr_prob = {} # Will caclculate our current position's probabilities
            next_prob = {} # Will contain the new position's probabilities
            tb = {}        # Contains the computed traceback as {current_state: previous} entries

            for next_state in self.hidden_states:
                for curr_state in self.hidden_states:
                    curr_prob[curr_state] = previous[curr_state] + np.log10(self.trans_probs[curr_state][next_state])

                # This max function acts as a argmax. This is because the key parameter can take a function
                # to determine how max is computed. Here we are telling it to base it on the values of the keys
                # and not the keys themselves and then return the key matching the max value
                origin = max(curr_prob, key=curr_prob.get)

                # We use that origin the next states probability based on the current emission
                next_prob[next_state] = np.log10(self.emit_probs[next_state][base]) + curr_prob[origin]
                tb[next_state] = origin
            return next_prob, tb

        def get_traceback(traceback, last_origin):
            """Nested function that parses the traceback dict and constructs the most optimal
            path of states given the sequence

            Args:
                traceback (dict of str): The traceback of all positions to their origins
                last_origin (str): the max state from last position of the probability matrix

            Returns:
                tb (str):  the rest of the path, starting from last_origin
            """
            tb = ''

            # Reverse the traceback so that we start at the end
            for pos in reversed(traceback):
                # We already determine last_origin based on the final outcome
                # of the probability matrix
                prev_origin = pos[last_origin]

                # Keep adding to our sequence of optimal origins
                tb += prev_origin

                # Update for the next iteration
                last_origin = prev_origin
            return tb

        traceback = []

        first_base = sequence[0]

        # Start off by using the initial conditions and the first emission of the sequence
        previous = {state: np.log10(self.init_probs[state]) + np.log10(self.emit_probs[state][first_base]) for state in self.hidden_states}

        # Go through all other positions and keep track of the running total of probabilities
        for base in sequence[1:]:
            update_previous, update_tb = update_probs(base, previous)
            previous = update_previous
            traceback.append(update_tb)

        # Find the max state at the final position
        result = max(previous, key=previous.get)

        result += get_traceback(traceback, result)

        # Since Traceback starts at the end and works forward,
        # we need to reverse the result
        return result[::-1]

    # 2e. Baum-Welch: learn the numbers from unlabelled sequences

    # NOTE (Project 11): optional for this project. The loop has no maximum
    # number of rounds, so it only stops when the model stops changing.
    def baum_welch(self, sequences, pseudocount = 1e-100):
        """Baum-Welch is an EM-algorithm that finds the maximum likelihood estimate of
        the parameters of a HMM given a set of observed emission sequences.

        Note: Used when the user doesn't know all/any of the HMM's probabilities.

        Args:
            sequences (list of str): all the sequences used for training the HMM
            pseudocount (number): some pseudocount to prevent ZeroDivisionError (default: 1e-100)
        """
        def init_bw(pseudocount):
            """Initializes the pseudocount-filled probability matrices for init, trans, and emit

            Args:
                pseudocount (number): some pseudocount to prevent ZeroDivisionError

            Returns:
                init (dict of floats): Pseudocount-filled matrix for initial steps
                trans (dict of dict of floats): Pseudocount-filled matrix for transition probabilities from one state to another given a state
                emit (dict of dict of floats): Pseudocount-filled matrix for emission probabilities of a letter given a state
            """
            init = {state: pseudocount for state in self.hidden_states}
            trans = {state: {next_state: pseudocount for next_state in self.hidden_states} for state in self.hidden_states}
            emit = {state: {letter: pseudocount for letter in self.alphabet} for state in self.hidden_states}
            return init, trans, emit

        def proc_seq(outer, seq, init, trans, emit):
            """Processes a given sequence such that init, trans, and emit
            are updated as specific emission are computed.

            Args:
                outer (float): the sum of observed sequence probabilities
                init (dict of floats): β probabilities for initial steps
                trans (dict of dict of floats): Transition probabilities from one state to another given a state
                emit (dict of dict of floats): Emission probabilities of a letter given a state

            Returns:
                outer (float): incremented sum of observed sequence probabilities
                init (dict of floats): Scaled β probabilities for initial steps
                trans (dict of dict of floats): Scaled Transition probabilities from one state to another given a state
                emit (dict of dict of floats): Scaled Emission probabilities of a letter given a state
            """
            prob_forward, forward = self.forward(seq)
            prob_backward, backward = self.backward(seq)

            # Fun Durbin step because, ummm...stats?
            # Generally speaking, most will only use either the forward or the backward
            # probability of the sequence...not both. However, these two probabilities
            # should be nearly the identical and I like being conservative. So I use the
            # average and everybody is included.
            outer += (prob_forward + prob_backward)/2

            # As I go through the sequence one emission at a time...
            for i, emission in enumerate(seq):
                # and visit each possible state that emission can be from...
                for state in self.hidden_states:
                    # I need to take into account the very first observation coming from the initial step
                    if i == 0:
                        init[state] += forward[state][i] * backward[state][i]
                    # and update the emission matrix for every emission observed at the given step
                    emit[state][emission] += forward[state][i] * backward[state][i]

                    if i == len(seq) - 1:
                        break # I have reached the end of the sequence wrt to transitions, so I stop

                    # Transitions are fun because it is always based on where it can go from where it is.
                    # Therefore we are always looking ahead
                    trans_emission = seq[i+1]
                    for next_state in self.hidden_states:
                        # Based on the 'future' state given our 'current' state, we use the probability of
                        # the next emission at the next position at the next state to update our transition
                        # matrix
                        trans[state][next_state] += (
                            forward[state][i]
                            * self.trans_probs[state][next_state]
                            * self.emit_probs[next_state][trans_emission]
                            * backward[next_state][i+1]
                        )

            return outer, init, trans, emit

        def scale_step(outer, init, trans, emit):
            """Scales all the probability matrices based on the sum of
            observed sequence probabilities.

            Args:
                outer (float): the sum of observed sequence probabilities
                init (dict of floats): β probabilities for initial steps
                trans (dict of dict of floats): Transition probabilities from one state to another given a state
                emit (dict of dict of floats): Emission probabilities of a letter given a state

            Returns:
                init (dict of floats): Scaled β probabilities for initial steps
                trans (dict of dict of floats): Scaled Transition probabilities from one state to another given a state
                emit (dict of dict of floats): Scaled Emission probabilities of a letter given a state
            """
            # Use that fun outer denominator we have been keeping track of. However,
            # if only one sequence is provided, the user could just use the posterior
            # (or forward_backward algorithm) instead.
            # For each of the matrices, we are essentially dividing all of our observed
            # probabilities by the probability of the sequences. If we don't we will greatly
            # underestimate our probabilities and likely hit an underflow issue
            for state in self.hidden_states:
                init[state] /= outer
                for letter in self.alphabet:
                    emit[state][letter] /= outer
                for other_state in self.hidden_states:
                    trans[state][other_state] /= outer

            # I think this is the Maximization step. However, since all of our probabilities
            # should just sum to 1 for any given state, this shouldn't have a large impact
            init_sum = sum(init.values())
            emit_sum = {state: sum(emit[state].values()) for state in self.hidden_states}
            trans_sum = {state: sum(trans[state].values()) for state in self.hidden_states}

            for state in self.hidden_states:
                init[state] /= init_sum
                for letter in self.alphabet:
                    emit[state][letter] /= emit_sum[state]
                for other_state in self.hidden_states:
                    trans[state][other_state] /= trans_sum[state]
            return init, trans, emit

        converged = False
        count = 0

        while not converged:
            init, trans, emit = init_bw(pseudocount)

            # This is only used if there are multiple sequences
            # otherwise, forward-backward would be okay
            outer = 0

            for seq in sequences:

                # Send each sequence to processing
                outer, init, trans, emit = proc_seq(outer, seq, init, trans, emit)

            # Now scale the probability matrices based on sum of observed sequence probabilities
            init, trans, emit = scale_step(outer, init, trans, emit)

            # Used for convergence checking
            old = deepcopy(self)

            # Update the model
            self.init_probs = init
            self.emit_probs = emit
            self.trans_probs = trans

            count += 1
            # Utilize that special HMM.__eq__ method
            if self == old:
                converged = True
                print(f'Converged after {count} iterations')


# PART 3: Profile HMM (our work, Project 11)

GAP = "-"
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"   # the 20 standard amino acids

import math                            # natural logs for Stages 6-7 (Part 0 is left as provided)
import random                          # random sequences for the Stage 7 threshold

NEG_INF = float("-inf")                # log(0): an impossible step


def safe_log(prob):
    """Natural log, except log(0) = -inf (math.log(0) would crash)."""
    return NEG_INF if prob == 0 else math.log(prob)


def log_sum_exp(values):
    """Add probabilities stored as logs: return log(e^v1 + e^v2 + ...)."""
    values = list(values)
    if not values:
        return NEG_INF
    largest = max(values)
    if largest == NEG_INF:             # every value impossible (avoids -inf - -inf = nan)
        return NEG_INF
    return largest + math.log(sum(math.exp(v - largest) for v in values))


# Stage 1. Read the MSA and classify columns                              DONE
#   - read every sequence; check they all have the same aligned length
#   - for each column: count gaps and residues
#   - match column if FEWER than half have a gap, otherwise insertion column
#   - number the match columns M1..ML (L = profile length); an insertion
#     column belongs to the insert state after the last match column (I0..IL)

def read_fasta(path):
    """Return a list of (name, sequence) pairs, in file order."""
    records = []
    name = None
    seq_parts = []

    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:                      # skip blank lines
                continue
            if line.startswith(">"):          # a new record starts
                if name is not None:
                    records.append((name, "".join(seq_parts)))
                name = line[1:].strip()
                seq_parts = []
            else:                             # sequence line (may be split over lines)
                seq_parts.append(line.upper())

    if name is not None:                      # save the last record
        records.append((name, "".join(seq_parts)))

    if not records:
        raise ValueError(f"no sequences found in {path}")
    return records


def check_equal_length(records):
    """Stop with a clear error if the sequences are not all the same aligned length."""
    lengths = {name: len(seq) for name, seq in records}
    if len(set(lengths.values())) != 1:
        raise ValueError(f"sequences have different aligned lengths: {lengths}")
    return next(iter(lengths.values()))


def classify_columns(records):
    """
    Return one dict per alignment column:
        {"column", "letters", "gaps", "residues", "type", "state"}
    type is "match" or "insert"; state is e.g. "M2" or "I2".
    """
    sequences = [seq for _, seq in records]
    n_seqs = len(sequences)
    n_cols = check_equal_length(records)

    columns = []
    match_count = 0                           # how many match columns seen so far

    for c in range(n_cols):
        letters = [seq[c] for seq in sequences]
        gaps = letters.count(GAP)
        residues = n_seqs - gaps

        if gaps < n_seqs / 2:                 # fewer than half are gaps
            match_count += 1
            col_type, state = "match", f"M{match_count}"
        else:                                 # at least half are gaps
            col_type, state = "insert", f"I{match_count}"

        columns.append({"column": c + 1, "letters": letters, "gaps": gaps,
                        "residues": residues, "type": col_type, "state": state})
    return columns


def print_stage1(path):
    """Printout for Stage 1: the alignment, the column table, and L."""
    records = read_fasta(path)
    columns = classify_columns(records)
    n_seqs = len(records)
    L = sum(col["type"] == "match" for col in columns)

    print("=" * 60)
    print(f"STAGE 1: {path}")
    print("=" * 60)

    print(f"\n1. Read {n_seqs} sequences, all of aligned length {len(columns)}:\n")
    width = max(len(name) for name, _ in records)
    for name, seq in records:
        print(f"   {name:<{width}}  {' '.join(seq)}")

    print(f"\n2. Column classification (match if gaps < {n_seqs}/2 = {n_seqs / 2}):\n")
    print(f"   {'col':>3}  {'letters':<{2 * n_seqs}} {'gaps':>4} {'res':>4}  {'gap %':>6}  type    state")
    for col in columns:
        pct = 100 * col["gaps"] / n_seqs
        print(f"   {col['column']:>3}  {' '.join(col['letters']):<{2 * n_seqs}} "
              f"{col['gaps']:>4} {col['residues']:>4}  {pct:>5.0f}%  "
              f"{col['type']:<7} {col['state']}")

    match_cols = [col["column"] for col in columns if col["type"] == "match"]
    insert_cols = [(col["column"], col["state"]) for col in columns if col["type"] == "insert"]
    print(f"\n3. Profile length L = {L}")
    print("   Match columns (alignment column -> state): "
          + ", ".join(f"{c} -> M{i + 1}" for i, c in enumerate(match_cols)))
    if insert_cols:
        print("   Insert columns: " + ", ".join(f"{c} -> {s}" for c, s in insert_cols))
    else:
        print("   Insert columns: none")
    print()


# Stage 2. Build the states and allowed moves                             DONE
#   - states: M0 (Begin), I0, then M_i, I_i, D_i for i = 1..L, then M_(L+1) (End)
#   - from M_k, I_k or D_k you may go to M_(k+1), I_k, or D_(k+1)
#   - End has no moves out; there is no D after the last column

def build_states(L):
    """Return every state, left to right: M0 (Begin), I0, M1, I1, D1, ..., M(L+1) (End)."""
    states = ["M0", "I0"]                     # Begin, then the insert state before column 1
    for k in range(1, L + 1):
        states += [f"M{k}", f"I{k}", f"D{k}"]
    states.append(f"M{L + 1}")                # End
    return states                             # 3L + 3 states


def allowed_next(state, L):
    """Return the states this state is allowed to move to."""
    if state == f"M{L + 1}":                  # End: no moves out
        return []
    k = int(state[1:])                        # the number in the name: "D2" -> 2
    moves = [f"M{k + 1}", f"I{k}"]            # next match, or this column's insert
    if k + 1 <= L:                            # no delete state after the last column
        moves.append(f"D{k + 1}")
    return moves


def predecessors(L):
    """Return {state: [states that can move INTO it]}. Forward and Viterbi need this."""
    into = {s: [] for s in build_states(L)}
    for s in build_states(L):
        for nxt in allowed_next(s, L):
            into[nxt].append(s)
    return into


# Stage 3. Label each sequence with its path                              DONE
#   - letter in a match column -> M_k;  gap in a match column -> D_k
#   - letter in an insert column -> I_k; gap in an insert column -> skip
#   - k comes from the Stage 1 state label, NOT the column number
#   - example: "V---N" -> M0, M1, D2, M3, M4

def label_paths(records, columns, L):
    """Return [(name, path)], one state path per sequence, from M0 (Begin) to M(L+1) (End)."""
    paths = []
    for name, seq in records:
        path = ["M0"]                                   # every path starts at Begin
        for col in columns:
            letter = seq[col["column"] - 1]             # this sequence's letter in this column
            k = int(col["state"][1:])                   # state number from Stage 1, e.g. "M3" -> 3
            if col["type"] == "match":
                if letter != GAP:
                    path.append(f"M{k}")                # letter in a real column: match
                else:
                    path.append(f"D{k}")                # dash in a real column: skipped (delete)
            elif letter != GAP:
                path.append(f"I{k}")                    # letter in an extra column: insert
            # dash in an extra column: nothing to record
        path.append(f"M{L + 1}")                        # every path ends at End
        paths.append((name, path))
    return paths


# Stage 4. Count letters -> emit_probs                                    DONE
#   - match M_k: (count of letter in its column + b) / (total + 20b)
#   - insert I_k: ONE shared background table from all residues
#   - D, Begin, End: no emissions (left out of emit_probs = silent)

def estimate_emissions(records, columns, L, alphabet=AMINO_ACIDS, b=1):
    """Return (emit_probs, background). D states, M0 and End get no emissions (silent)."""
    emit = {}

    # Match states: letters in that column only, gaps removed
    for col in columns:
        if col["type"] == "match":
            residues = [x for x in col["letters"] if x in alphabet]   # drops "-"
            total = len(residues) + b * len(alphabet)                 # e.g. 4 + 20 = 24
            emit[col["state"]] = {a: (residues.count(a) + b) / total for a in alphabet}

    # Insert states: one background table from every letter in the file
    all_residues = [x for _, seq in records for x in seq if x in alphabet]
    total = len(all_residues) + b * len(alphabet)                     # e.g. 13 + 20 = 33
    background = {a: (all_residues.count(a) + b) / total for a in alphabet}
    for k in range(L + 1):                                            # I0 .. IL
        emit[f"I{k}"] = dict(background)                              # a copy for each

    return emit, background


# Stage 5. Count moves -> trans_probs, and init_probs                     DONE
#   - count every arrow in the Stage 3 paths (D states DO count)
#   - add the pseudocount to ALLOWED moves only, then divide by the row total
#   - init_probs: Begin (M0) = 1.0, everything else 0.0

def estimate_transitions(paths, L, a=1):
    """Return (trans_probs, init_probs). Pseudocount a goes on ALLOWED moves only."""
    states = build_states(L)

    # 1. Count every move in every path (moves into and out of D states DO count)
    counts = {s: {} for s in states}
    for _, path in paths:
        for s, nxt in zip(path, path[1:]):
            counts[s][nxt] = counts[s].get(nxt, 0) + 1

    # 2. Turn each state's counts into probabilities
    trans = {}
    for s in states:
        moves = allowed_next(s, L)
        if not moves:                       # End: no moves out
            trans[s] = {}
            continue
        total = sum(counts[s].get(m, 0) for m in moves) + a * len(moves)   # e.g. 4 + 3 = 7
        trans[s] = {m: (counts[s].get(m, 0) + a) / total for m in moves}
        # forbidden moves are never added, so they stay exactly 0

    # 3. Start probabilities: every path starts at Begin
    init = {s: 0.0 for s in states}
    init["M0"] = 1.0

    return trans, init


# The ProfileHMM class: Stages 1-5 together; Stages 6-7 will be added here
#   - wraps the pieces instead of inheriting, so BaseHMM's checks (which join
#     state names and reject silent states) never run

class ProfileHMM:
    """A profile HMM built from an MSA. Attribute names follow HMM.py."""

    def __init__(self, msa_path, alphabet=AMINO_ACIDS, b=1, a=1):
        # Stage 1: read the alignment and sort the columns
        self.records = read_fasta(msa_path)
        self.columns = classify_columns(self.records)
        self.profile_length = sum(col["type"] == "match" for col in self.columns)
        L = self.profile_length

        # Stage 2: build the board
        self.alphabet = alphabet
        self.hidden_states = build_states(L)
        self.begin, self.end = "M0", f"M{L + 1}"
        self.predecessors = predecessors(L)

        # Stages 3-5: learn the probabilities
        self.paths = label_paths(self.records, self.columns, L)
        self.emit_probs, self.background = estimate_emissions(self.records, self.columns, L, alphabet, b)
        self.trans_probs, self.init_probs = estimate_transitions(self.paths, L, a)

    def is_silent(self, state):
        """D states, Begin and End have no emissions."""
        return state not in self.emit_probs

    def export(self, precision=3):
        """Return the three tables as JSON text (uses to_json from PART 0)."""
        return to_json({"init_probs": self.init_probs,
                        "trans_probs": self.trans_probs,
                        "emit_probs": self.emit_probs}, precision)


    # Stage 6. Forward / Viterbi with silent states (following ProfileHMMs.html)
    #   - table row i = "the first i letters have been read" (row 0 = none yet)
    #   - emitting state (M, I): uses up letter i, so it looks back to row i - 1
    #   - silent state (D):      uses up nothing, so it looks at the SAME row i
    #   - states are visited left to right (build_states order), so a D state's
    #     predecessors in the same row are always filled in first
    #   - Begin starts row 0; End is reached after the last letter, without one
    #   - everything is in natural logs, so long sequences cannot underflow

    def _check_sequence(self, sequence):
        """Stop with a clear error if a letter is not in the alphabet."""
        for letter in sequence:
            if letter not in self.alphabet:
                raise ValueError(f"unknown letter '{letter}' (not in the alphabet)")

    def _cell_inputs(self, i, state, sequence):
        """For one cell: the row its predecessors sit in, and its log emission (0 if silent)."""
        if self.is_silent(state):
            return i, 0.0                                   # same row, nothing emitted
        letter = sequence[i - 1]                            # row i emits letter i (Python index i - 1)
        return i - 1, safe_log(self.emit_probs[state][letter])

    def forward(self, sequence):
        """
        Return (log_px, table): log P(sequence | profile HMM), adding up every path.
            table[i][state]: log chance of reading the first i letters and being in state
        """
        self._check_sequence(sequence)
        n = len(sequence)
        table = [{s: NEG_INF for s in self.hidden_states} for _ in range(n + 1)]
        table[0][self.begin] = 0.0                          # log(1): every path starts at Begin

        for i in range(n + 1):
            for state in self.hidden_states:
                if state in (self.begin, self.end):
                    continue
                if not self.is_silent(state) and i == 0:    # an emitting state needs a letter
                    continue
                prev_row, log_emit = self._cell_inputs(i, state, sequence)
                roads_in = [table[prev_row][p] + safe_log(self.trans_probs[p][state])
                            for p in self.predecessors[state]]
                table[i][state] = log_sum_exp(roads_in) + log_emit

        # End is silent: it follows the last letter without using one
        log_px = log_sum_exp(table[n][p] + safe_log(self.trans_probs[p][self.end])
                             for p in self.predecessors[self.end])
        table[n][self.end] = log_px
        return log_px, table

    def viterbi(self, sequence):
        """
        Return (path, best_log_prob): the single most likely state path, as a LIST
        from Begin (M0) to End, and its log probability.
        """
        self._check_sequence(sequence)
        n = len(sequence)
        score = [{s: NEG_INF for s in self.hidden_states} for _ in range(n + 1)]
        arrow = [{s: None for s in self.hidden_states} for _ in range(n + 1)]   # (prev_state, prev_row)
        score[0][self.begin] = 0.0

        for i in range(n + 1):
            for state in self.hidden_states:
                if state in (self.begin, self.end):
                    continue
                if not self.is_silent(state) and i == 0:
                    continue
                prev_row, log_emit = self._cell_inputs(i, state, sequence)
                best, came_from = NEG_INF, None
                for p in self.predecessors[state]:          # keep the best road in (first one on a tie)
                    road = score[prev_row][p] + safe_log(self.trans_probs[p][state])
                    if road > best:
                        best, came_from = road, p
                score[i][state] = best + log_emit
                arrow[i][state] = (came_from, prev_row)

        # Termination: the best state to leave for End
        best, came_from = NEG_INF, None
        for p in self.predecessors[self.end]:
            road = score[n][p] + safe_log(self.trans_probs[p][self.end])
            if road > best:
                best, came_from = road, p
        if best == NEG_INF:
            raise ValueError("no possible path for this sequence")

        # Traceback: follow the arrows back to Begin (D states keep the same row)
        path = [self.end]
        state, row = came_from, n
        while state != self.begin:
            path.append(state)
            state, row = arrow[row][state]
        path.append(self.begin)
        path.reverse()
        return path, best

    @staticmethod
    def explain_path(sequence, path):
        """Pair each state on a path with the letter it emitted: [(state, letter or '-')]."""
        rows, letters = [], iter(sequence)
        for state in path[1:-1]:                            # skip Begin and End
            rows.append((state, "-" if state.startswith("D") else next(letters)))
        return rows


    # Stage 7. Log-odds score and threshold
    #   - score = log P(seq | profile) - log P(seq | background)
    #   - background (null model): each letter drawn independently, 1/20 each
    #   - threshold: chosen WITHOUT the test file. Score random sequences of the
    #     same length drawn from the background, and put the cutoff where only
    #     a fraction `fpr` of them (default 1%) would pass

    def uniform_background(self):
        """The null model: every letter equally likely (1/20 for proteins)."""
        return {a: 1 / len(self.alphabet) for a in self.alphabet}

    def log_odds(self, sequence, background=None):
        """log P(sequence | profile) - log P(sequence | background), in natural logs.
        Positive means the sequence looks more like the family than like random protein."""
        background = background or self.uniform_background()
        log_px, _ = self.forward(sequence)
        log_null = sum(safe_log(background[x]) for x in sequence)
        return log_px - log_null

    def null_scores(self, length, n=10000, seed=2026, background=None):
        """Log-odds scores of n random sequences of this length, drawn from the background (sorted)."""
        background = background or self.uniform_background()
        rng = random.Random(seed)                           # fixed seed: same numbers every run
        letters, weights = list(background), list(background.values())
        scores = [self.log_odds("".join(rng.choices(letters, weights, k=length)), background)
                  for _ in range(n)]
        return sorted(scores)

    def threshold(self, length, fpr=0.01, n=10000, seed=2026):
        """The score that only a fraction fpr of random sequences of this length exceed."""
        key = (length, fpr, n, seed)
        if not hasattr(self, "_threshold_cache"):
            self._threshold_cache = {}
        if key not in self._threshold_cache:
            null = self.null_scores(length, n, seed)
            self._threshold_cache[key] = (null[int((1 - fpr) * n)], null)
        return self._threshold_cache[key]

    def score(self, sequence, fpr=0.01, n=10000, seed=2026):
        """Everything needed to report one sequence: scores, threshold, p-value, call, best path."""
        cutoff, null = self.threshold(len(sequence), fpr, n, seed)
        lo = self.log_odds(sequence)
        path, _ = self.viterbi(sequence)
        return {"sequence": sequence,
                "log_px": self.forward(sequence)[0],
                "log_odds": lo,
                "bits": lo / math.log(2),                   # same score in bits (log base 2)
                "threshold": cutoff,
                "p_value": sum(x >= lo for x in null) / len(null),   # share of random sequences scoring as high
                "is_motif": lo > cutoff,
                "path": path}


# PART 4: Run this file directly to see a printout
#   python HMM.py phmm_train_motif1.fasta phmm_train_motif2.fasta

if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Build profile HMMs from MSAs and score test sequences.")
    parser.add_argument("msas", nargs="+", help="training MSA(s) in FASTA format")
    parser.add_argument("--test", help="FASTA file of unaligned sequences to score")
    args = parser.parse_args()

    for msa_path in args.msas:
        print_stage1(msa_path)
        model = ProfileHMM(msa_path)
        print(f"Profile HMM: L = {model.profile_length}, {len(model.hidden_states)} states")

        if args.test:
            print(f"\nScores against {msa_path} (log-odds in nats; cutoff = 1% false-positive rate)\n")
            print(f"   {'name':<12} {'sequence':<10} {'log-odds':>9} {'cutoff':>8} {'p-value':>8}  call   Viterbi path")
            for name, seq in read_fasta(args.test):
                r = model.score(seq)
                call = "MOTIF" if r["is_motif"] else "-"
                print(f"   {name:<12} {seq:<10} {r['log_odds']:>9.3f} {r['threshold']:>8.3f} "
                      f"{r['p_value']:>8.4f}  {call:<6} {' '.join(r['path'])}")
        print()
