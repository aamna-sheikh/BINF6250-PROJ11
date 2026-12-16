# BINF6250 - Project 11: Profile Hidden Markov Models

# Introduction

Project 11 expands the Hidden Markiv Model into a Profile Hidden Markov Model. Previous projects covered the Viterbi, Forward, Backward and Forward-Backward algorithms. Lastly, we implemented the Baum-Welch algorithm, which also made use of the previous algorithms. A profile Hidden Markov Models is built from a multiple sequence alignment, and some of its states are silent, which means they do not emit anything. Those silent stated were definitely the the challenge of this assignament. Before writing any code, we got together as a team to design and decide on the pseudocode that is followed here. Many adaptations were made throughtout the process of building the program.

# Running the Notebook

The implementation and testing are contained in `project11.ipynb`. Ensure that `HMM.py` and the following FASTA files are located in the same directory as the notebook:

- `phmm_train_motif1.fasta`
- `phmm_train_motif2.fasta`
- `phmm_test_sequences.fasta`

Run the notebook cells sequentially to construct the profile HMMs, estimate model parameters, validate the implementation, and score the test sequences.

The required Python libraries can be installed using:

    pip install numpy pandas

The remaining imports are part of the Python standard library.

# Pseudocode
```
CLASS ProfileHMM (inherits HMM from HMM.py)
    profile_length ← number of match states L
    alphabet       ← "ACDEFGHIKLMNPQRSTVWY"
    hidden_states  ← Build States(profile_length)
    init_probs     ← Begin: 1, every other state: 0
    emit_probs     ← none until Initialize From MSA
    trans_probs    ← none until Initialize From MSA

    # ==================== Overrides of the parent HMM ====================

    PROCEDURE _initialize_random(seed)
        # Override: do nothing. The parent would fill missing parameters with
        # random values, including emissions for silent states
        return

    PROCEDURE hidden_states setter(states)
        # Override: store the states as a list. The parent joins them into
        # one string, which only works for one-character names
        store states as a list

    PROCEDURE emit_probs setter(emissions)
        # Override: the parent check does not allow silent states
        if emissions is none: store none; return
        if there is not one row per state: raise error
        for each state
            if state is silent and its row is not empty: raise error
            if state emits and its row does not cover the alphabet or sum to 1: raise error
        store emissions

    # ==================== Model structure ====================

    PROCEDURE Build States(profile_length)
        # Order: M0, I0, M1, I1, D1, …, ML, IL, DL, M(L+1)
        # Every deletion state comes after all states that lead into it
        states ← [Begin, I(0)]
        for column_number ← 1 to profile_length
            append M(column_number), I(column_number), D(column_number) to states
        append End to states
        return states

    PROCEDURE Is Silent(state)
        return true if state is Begin, End or a deletion state

    PROCEDURE Allowed Next States(state)
        if state is End: return empty list
        position ← number in the state's name
        if position is profile_length: return [End, I(position)]
        return [M(position + 1), I(position), D(position + 1)]

    PROCEDURE Previous States(state)
        return every state that has state in its Allowed Next States

    # ==================== Building the model from an MSA ====================

    PROCEDURE Initialize From MSA(aligned_sequences, pseudocount ← 1, gap_threshold ← 0.5)
        if pseudocount < 0: raise error
        is_match ← Find Match Columns(aligned_sequences, gap_threshold)
        if number of match columns ≠ profile_length: raise error
        emit_probs  ← Estimate Match Emissions + Estimate Insert Emissions
        trans_probs ← Estimate Transitions(aligned_sequences, is_match, pseudocount)
        # Assigned through setters, so both are checked for valid probabilities

    PROCEDURE Find Match Columns(aligned_sequences, gap_threshold)
        if the sequences have different lengths: raise error
        for each column j
            gap_fraction ← (sequences with a gap in column j) ÷ (number of sequences)
            is_match[j] ← gap_fraction < gap_threshold
        return is_match

    PROCEDURE Label Sequence(aligned_sequence, is_match)
        state_path ← [Begin]
        match_number ← 0
        for each column j with character c
            if is_match[j]
                match_number ← match_number + 1
                append D(match_number) if c is a gap, else M(match_number)
            else if c is not a gap
                append I(match_number)
            # insert column with a gap: no state
        append End
        return state_path

    PROCEDURE Count Transitions(aligned_sequences, is_match)
        for each aligned_sequence
            path ← Label Sequence(aligned_sequence, is_match)
            for each consecutive pair (state, next_state) in path
                counts[state → next_state] ← counts[state → next_state] + 1
        return counts

    PROCEDURE Estimate Match Emissions(aligned_sequences, is_match, pseudocount)
        if pseudocount < 0: raise error
        for each match column, numbered k ← 1 to profile_length
            residue_counts[residue] ← pseudocount, for every residue
            add 1 for each non-gap residue in the column
            emit_probs[M(k)][residue] ← residue_counts[residue] ÷ sum of residue_counts

    PROCEDURE Estimate Insert Emissions(aligned_sequences, pseudocount)
        if pseudocount < 0: raise error
        background[residue] ← (count of residue in whole alignment + pseudocount) ÷ total
        for k ← 0 to profile_length: emit_probs[I(k)] ← copy of background
        Begin, End and every D(k) ← empty mapping (silent)

    PROCEDURE Estimate Transitions(aligned_sequences, is_match, pseudocount)
        if pseudocount < 0: raise error
        counts ← Count Transitions(aligned_sequences, is_match)
        for each state in hidden_states
            trans_probs[state][every state] ← 0
            if state is End: trans_probs[End][End] ← 1; continue
            for each next_state in Allowed Next States(state)
                weight[next_state] ← counts[state → next_state] + pseudocount
            if sum of weights is 0
                # never visited and pseudocount 0
                for each next_state in Allowed Next States(state)
                    trans_probs[state][next_state] ← 1 ÷ number of allowed next states
            else
                for each next_state in Allowed Next States(state)
                    trans_probs[state][next_state] ← weight[next_state] ÷ sum of weights

    # ==================== Helpers ====================

    PROCEDURE Safe Log(p)
        return −∞ if p is 0, else log(p)

    PROCEDURE Log Sum(log_values)
        # log-sum-exp: log of the sum of exp(values), without underflow
        if every value is −∞: return −∞
        biggest ← largest finite value
        return biggest + log(sum of exp(value − biggest) over finite values)

    PROCEDURE Check Sequence(query)
        if query has a symbol not in the alphabet: raise error

    PROCEDURE Predecessor Row(state, i)
        if state is Begin or End: skip (handled separately)
        if state is a deletion state: return i          # silent, same row
        if i is 0: skip                                 # no residue to emit yet
        return i − 1

    PROCEDURE Normalize(counts, pseudocount, fallback)
        weight[key] ← counts[key] + pseudocount
        if sum of weights is 0: return copy of fallback
        return weight[key] ÷ sum of weights, for every key

    # ==================== Viterbi ====================

    PROCEDURE viterbi(query)
        Check Sequence(query)
        viterbi_log[i][state] ← (−∞, none, none) for rows 0 … n
        viterbi_log[0][Begin] ← (0, none, none)
        for i ← 0 to n
            for each state in hidden_states, in order
                row ← Predecessor Row(state, i); skip if none
                best ← max over previous_state of
                       viterbi_log[row][previous_state] + log(trans_probs[previous_state][state])
                if state emits: best ← best + log(emit_probs[state][query[i − 1]])
                store (best, best previous_state, row)
        best_score, last_state ← max over states into End of
                                 viterbi_log[n][state] + log(trans_probs[state][End])
        if best_score is −∞: raise error (no valid path)
        follow stored pointers from last_state back to Begin
        return full path Begin … End, best_score

    PROCEDURE path_to_alignment(state_path, query)
        match → uppercase residue, insert → lowercase residue, delete → "-"

    # ==================== Forward and Backward ====================

    PROCEDURE forward_table(query)
        Check Sequence(query)
        same table as viterbi, but each cell is the Log Sum over previous states
        log_P ← Log Sum over states into End of forward_log[n][state] + log(trans_probs[state][End])
        return forward_log, log_P

    PROCEDURE forward(query)
        return log_P from forward_table(query)          # log P(x | model)

    PROCEDURE backward_table(query)
        Check Sequence(query)
        fill backward_log from row n down to 0, states in reverse order
        End reachable only from row n; deletion states use the same row;
        emitting states use row i + 1 and emit query[i]
        return backward_log, backward_log[0][Begin]

    PROCEDURE backward(query)
        return the total from backward_table(query)     # must equal forward

    PROCEDURE forward_backward(query)
        f, log_P ← forward_table(query); b ← backward_table(query)
        if log_P is −∞: raise error (no valid path)
        for each emitting state k and position i
            posterior[k][i] ← exp(f[i + 1][k] + b[i + 1][k] − log_P)
        silent states: posterior 0 at every position
        return posterior

    # ==================== Scoring ====================

    PROCEDURE log_odds(query, null_probs ← uniform 1/20)
        Check Sequence(query)
        return forward(query) − sum of log(null_probs[residue]) over the query

    # ==================== Baum-Welch ====================

    PROCEDURE expected_counts(sequence)                 # E-step
        f, log_P ← forward_table(sequence); b ← backward_table(sequence)
        if log_P is −∞: raise error (no valid path)
        posterior ← posteriors from f and b (as in forward_backward)
        emission_count[k][x_i] += posterior[k][i], for each emitting state k and position i
        for each row i and each state k with f[i][k] > −∞
            for each next_state l in Allowed Next States(k)
                l is End (only at i = n):  exp(f[n][k] + log a_kl − log_P)
                l is a deletion state:     exp(f[i][k] + log a_kl + b[i][l] − log_P)          # same row
                l emits (i < n):           exp(f[i][k] + log a_kl + log e_l(x_(i+1)) + b[i+1][l] − log_P)
                add the value to transition_count[k][l]
        return emission_count, transition_count, log_P

    PROCEDURE baum_welch(sequences, pseudocount ← 1e-100, max_iterations ← 100, threshold ← 1e-6)
        if pseudocount < 0 or the model is not built yet: raise error
        Check Sequence for every sequence
        repeat up to max_iterations
            sum expected_counts over all sequences
            total_log_likelihood ← sum of log_P over all sequences
            if change in total_log_likelihood < threshold: stop (converged)
            match states:  e_Mk ← Normalize(expected emission counts of M(k), pseudocount)
            insert states: pool counts over all I(k), Normalize once, copy to every I(k)
            silent states: empty mapping
            transitions:   allowed edges only, Normalize(expected transition counts, pseudocount);
                           every other entry 0; End → End ← 1
            a row with total 0 keeps its current values (the fallback in Normalize)
        return log-likelihood of each iteration
```

## Results and Observations

We constructed two profile HMMs with profile lengths of 3 and 6 for motif1 and motif2, respectively. We validated our implementation through 46 tests, including probability normalization, state paths, silent state handling, and comparisons against brute-force calculations.

After Baum-Welch refinement, the training log-likelihood improved for both models:

| Model | Before Baum-Welch | After Baum-Welch |
|---|---:|---:|
| Motif 1 | -36.476 | -21.827 |
| Motif 2 | -55.752 | -22.466 |

However, improving the training likelihood did not necessarily improve the separation between positive and negative test sequences. This highlights the limitations of training on small datasets and the potential for overfitting.

## Optimization

We optimized our implementation by caching predecessor and successor
states, precomputing log probabilities, and using Counter for
transition counting. We also improved FASTA parsing and introduced
optional parallel processing for Baum-Welch. These optimizations
retain the underlying algorithm and model structure.


# Questions to Consider
1. Why might a profile detect a distant family member that pairwise alignment with any single member would miss?
Pairwise alignment compares a query against a single sequence using position independent substitution matrices and uniform, adhoc gap penalties across the entire legth of the sequence. A profile gaind sensitivity over pairwise alignment for, posicion specific conservation; position specific tolerance for gaps; statistical power of the whole family; ensemble scoring. 

2. A position weight matrix (Project 03) is also position-specific. What can a profile HMM represent that a PWM cannot?
A position Weight Matrix is mathematically equivalent to a strepped-down, ungapped HMM consisting solely of a linear chain of match states with all transition probabilities fixed to 1. While it captures position specific residue preferences, a profile HMM adds several capabilities that a PWM cannot represent such as: Insertions and deletions; Position specific gap penalties and insert compositions; precise boundary detection and flanking mult hit architectures and sequential state dependencies. 

3. In Projects 08–10, every state emitted exactly one symbol per time step. What breaks in your Forward and Viterbi recursions when a state emits nothing? At which "time step" does a silent state live? 
Time step and sequence position "i" were locked together 1-to-1; every transition consumed one symbol, so every curle at position "i" depended on the previous column i-1. Silent states, such as Delete stated and silent Begin/end states, that 1-to-1 lock breaks. 4 things in the standard recursion no longer work; There is no emission term, The sequence index does not advance, evaluation order within position i now matters,Initializarion at i = 0 and Viterbi traceback change. The silent state does not have its own time step in the sequence, it lives at the sequence index i of the most recently emitted symbol.

4. Could a chain of deletion states loop back on itself? Why does the strictly left-to-right topology matter for silent states in particular?
No, a chain of deletion states cannot loop back on itself in a standard profile HMM.
In the Profile HMM architecture, transitions into match or delete states always strictly forward through the consensus columns, only insert states are allowed to have self-loops. Because silent transitions do not advance "i", the only way to fill them with standard dynamic programming is if the silent states form a Directed Acyclic Graph(DAG). the strictly left to right topology guarantess DAG STRUCTURES and gives an exact topological evalluation order at every position 1: Foward and Viterbi and backward.

5. Insertion states can transition to themselves. What length distribution does a self-loop imply for insertions?
A self-loop on a insertion state implies a geometric length distribution for insertions. It uses geometric because HMM only remembers one step back, the probability of extending an insertion does not depend on how many residuos have already been inserted. Generating an insertion of the length x requires transitioning into the insert state, taking the self-loop x-1 times, and then leaving the insert state. 

6. Why is a length-independent score essential when comparing test sequences of different lengths?
A raw HMM probability $P(x \mid \lambda)$ is too depenedent on sequence length to compare the test sequences of different directly. Those raw scores confound length with family membership will have probabilities that shrink with length and NLL-scores grow linearly with length. We can see that the length independency is essential for testing and search because it can apply a single decision threshhold  and a consistant statistical significance. In our implementation, we use log-odds scores to account for the background probability of each sequence. However, this does not make the scores completely independent of sequence length.

7. What background model is reasonable here? Where would its residue frequencies come from?
A single-state i.i.d. (independent and identically distributed) random sequence model is the standard, reasonable background (null) model $H_0$ here. In the model, sequences are generated without any position-specific conservation or domain structure. The background residue frequencies $p(\sigma)$ are estimated by counting observed amino acid (or nucleotide) frequencies across a large, representative sequence database. For our implementation, we used a uniform background distribution of 1/20 for each amino acid when calculating log-odds scores.

8. How will you choose a threshold separating positives from negatives in the test set? What evidence will you present that the threshold is not tuned to the very data it is evaluated on?
We can choose the classification threshold without touching the test set by empirical calibration on a held-out validation set or by a theoretical null model significance cutoff (P-value/E-value). To demonstrate that the evaluation is not circular, we can follow some evidences such as: strict data partitioning and sequence identity separation, pre-registration of the frozen threshold, the full curve evaluation and the sensitivity / robustness check across nearby cutoffs and random splits. Given the limited size of our dataset, we did not independently calibrate a classification threshold. Instead, we compared the log-odds scores of positive and negative test sequences.

9. The 50% rule is a heuristic. What happens to **L** and to the model if you used 30% or 70% instead? Is there a principled way to choose?
With a 30% gap threshold, L decreases: match states are restricted to more tightly conserved, nearly gap-free columns, and fewer sequences are routed through Delete states. With a 70% gap threshold, L increases: the model gains more Match, Insert and Delete states (3L + 3 in total), and some match states are estimated from only one or two residues. Yes, there are principled ways to choose. The two main alternatives are MAP model construction, which chooses the match columns by dynamic programming (Durbin et al. §5.7), and iterative model surgery, which adds or removes match states based on how the model is used.

10. Which insertion state does an insertion column belong to? Think about where it sits relative to the nearest match columns, including columns before the first match column and after the last.
An insertion column belongs to the insertion state indexed by the match column immediately preceding it—so an insertion sitting between match columns $M_j$ and $M_{j+1}$ belongs to $I_j$. If I think of M0 as position $0$, every insertion column simply takes the index of the nearest match (or start) column to its left


11. Why is the denominator of $e_{M_i}(a)$ "$+ 20b$"? What would it be for a DNA profile?
Because a protein match state emits from the 20 standard amino acids, adding a pseudocount $b$ to the numerator for each of the 20 possible amino acids increases the total sum of numerators by $20 \times b$. Including $+ 20b$ in the denominator ensures that the emission probabilities across all 20 amino acids still sum to $1$. For a DNA (or RNA) profile, match states emit from an alphabet of 4 nucleotides ($|\Sigma| = 4$). Adding the pseudocount $b$ to each of the 4 bases means the denominator term becomes $+ 4b$ (for example, $+ 4$ when using Laplace smoothing with $b = 1$).

12. Take one sequence from `phmm_train_motif1.fasta` and write out its labelled state path by hand. Does it pass through any $D$ states? Then reread the claim about deletion states and transition counts. If a path goes $M_2 \to D_3 \to M_4$, which transitions were used?
In phmm_train_motif1.fasta, columns 3 and 4 have 3 gaps out of 4, so they are insert columns, and the model has L = 3 match states, with $M_4$ as End. We chose seq2 (V---N), which does pass through a $D$ state, because its gap in column 2 falls in a match column: seq2 (V---N):
$M_0 \to M_1 \to D_2 \to M_3 \to M_4$

For comparison, here are the paths for the other three sequences (none of which pass through a $D$ state):
seq1 (VG--H): $M_0 \to M_1 \to M_2 \to M_3 \to M_4$
seq3 (VE--D): $M_0 \to M_1 \to M_2 \to M_3 \to M_4$
seq4 (IAADN): $M_0 \to M_1 \to M_2 \to I_2 \to I_2 \to M_3 \to M_4$ (uses the $I_2 \to I_2$ self-loop for the two inserted residues A and D)

A path going $M_2 \to D_3 \to M_4$ uses two transitions:
$M_2 \to D_3$ (a match-to-delete transition, which acts as a gap-initiation step1)
$D_3 \to M_4$ (a delete-to-match transition exiting the deletion)
This matters for Deletion states and transitions counts.  

13. The sum in the transition formula runs over $s''$. Over *which* states: every state in the model, or only the states $s$ is allowed to reach? What happens to the "forbidden" transitions if you choose wrongly?
In a canonical left-to-right Profile HMM, each state only has a small set of allowed transitions (typically 3 outgoing edges for internal states, such as `$M_j \to \{M_{j+1}, I_j, D_{j+1}\}$` or $I_j \to \{M_{j+1}, I_j, D_{j+1}\}$).
If I mistakenly sum over every state in the model (and add pseudocounts to all pairs $(s, s'')$), three things break: 1 - Forbidden transitions become non-zero, 2- Probability mass is diluted away from valid paths, and 3- The strictly left-to-right topology is violated.

14. Open `HMM.py` and read it before you design anything. What are the methods actually called, and what does each assume about every state emitting a symbol?
`HMM.py` has two classes. 
`BaseHMM` has the constructor, `_initialize_random`, and setters for `init_probs`, `trans_probs`, `emit_probs`, `hidden_states` and `alphabet`. `HMM` adds `forward`, `backward`, `forward_backward`, `viterbi` and `baum_welch`. 
Almost all of these methods assume that every state emits exactly one symbol at every position. The emission setter requires every state to have a full row that sums to 1, `_initialize_random` gives random emissions to every state, and the algorithms fill one column per residue with no End state. The `hidden_states` setter also joins the states into one string, so it only works with one-character names. 
 Only the constructor, the `init_probs` and `trans_probs` checks and `to_json` work for a profile HMM unchanged.

15. If the inherited methods may not be modified internally, where can you handle silent states? Is it possible at all, or must you argue for a change? Make the case in your README.
We handled silent states by overriding methods in our `ProfileHMM` class, which does not modify `HMM.py` at all: the parent's methods stay exactly as given, and Python uses our versions only for profile HMMs. We overrode `_initialize_random`, the `hidden_states` and `emit_probs` setters, and all five algorithms. We also considered removing the delete states so the parent's algorithms could run unchanged, but this fails because the parent has no End state, so a path that stops early would count as much as a complete one, and its `baum_welch` would give probabilities to transitions like M1 → M3. So handling silent states is possible without changing `HMM.py`, but only by replacing the algorithms, not by reusing them. If the file could be changed, we would suggest adding an `is_silent` method, storing states as a list, supporting an End state and working in log space.

16. Count the states in the example against the state list in section 2 and against the "$3L + 2$" figure above. Do all three agree? Are any states referenced in one structure but missing from another?
They do not all agree. The example has L = 4, and the state list contains 15 states (M0, I0, M1, I1, D1, …, M4, I4, D4, M5), which matches 3L + 3 = 15, not 3L + 2 = 14. The figure misses I0, because there are L + 1 insert states (I0 to IL), not L. Every state used by the example's labeled paths (M0 to M5, D2 and I3) is in the state list, so nothing is referenced that the list is missing. The other seven states (I0, I1, I2, I4, D1, D3 and D4) are in the list but never visited by the training sequences, so their probabilities come only from pseudocounts.

17. `D1` has a non-zero transition to `D2` while `M0 → D1` is 0.0. Can a pseudocounted model ever contain an exact zero? Should it?
M0 → D1 is only 0 with pseudocount 0. No training sequence starts with a gap, so D1 is never visited, and its row gets our uniform fallback of 1/3 per exit. Since D1 cannot be reached, that row never affects any probability. With any pseudocount above 0, no real edge is ever 0 (M0 → D1 is 1/7 with pseudocount 1), but a pseudocounted model still contains exact zeros, and it should: transitions that are not edges, like M1 → M3, stay exactly 0 to keep the model's left-to-right shape. What pseudocounts prevent is a zero on a real edge. With pseudocount 0, the sequence GAH, the motif missing its first residue, gets log P = −∞, while with pseudocount 1 it gets −8.16.


## Choosing Match Columns: the Gap Threshold

The first decision we had to make was which alignment columns are match columns and which are insert columns, because the match columns become the match states and set the size of the whole model. We followed the rule from Durbin et al.: a column is a match column if fewer than half of the sequences have a gap there, since a position most of the family shares is part of the motif, while a position where only one or two sequences have a residue is an extra insertion. In our example, column 2 has one gap out of four, so it stays a match column with a delete state for the gap, while column 4 has three gaps out of four, so the N in `VGSNH` comes from an insert state, which gave me 4 match states (motif1 ended up with 3 and motif2 with 6). I came to see the threshold as a trade-off: lowering it could lose positions that really are conserved, and raising it would create match states estimated from only one or two residues. With so few training sequences, a simple majority rule of 0.5 felt like the most reasonable choice, and I made it an argument (`gap_threshold`) so it can be changed.


## Successes

Our biggest success I want to mention how we as team were building previous assignaments where we used Object Oriented Program. It had its challenges at first, but we were able to make use of previous implementations on a more effective way. I want to consider a success hoe we hangle the different calling of those methods that in some cases needed to be modified to fit what we were planning for our algorithm and pseucode. I would say that we were able to build a great implementation of the profileHMM algoritm. An extensive testing and validation and also the use of the data provided on the project. It was challenging as the closing project needed to be, but it was rewarding. 

## Struggles

As funny as it sounds, GitHub is still a tool that we are getting used to: our code worked, but syncing branches and forks did not always go smoothly. Besides that, we struggled with adapting the functions provided in the assignment. For example, the constructor gave random emissions to our silent states and crashed the model before we could build it, and the `hidden_states` setter split names into separate characters. We had to understand the parent class on a deeper level to decide what we could reuse, what needed to be overridden, and what had to be rebuilt. The complexity of the algorithm also made it difficult to conceptualize how all the individual components worked together, especially beyond the small toy dataset provided. While working in a Jupyter Notebook allowed us to test each method as we developed it, the extensive testing made the notebook quite lengthy and potentially overwhelming for a reader. Given more time, we would have liked to organize our tests into a separate Python file. We worked as a team to navigate these challenges and make implementation decisions together.

# Personal Reflections
## Aamna
With the end-of-semester burnout kicking in, this was definitely a challenging project to finish. However, I enjoyed seeing how many of our previous projects came together, particularly how introducing silent states forced us to rethink algorithms we were already familiar with. Having the provided pseudocode was helpful, but figuring out what we could actually reuse and what needed to be adapted was an interesting challenge in itself. Looking back at how much we initially struggled with object-oriented programming, it was nice to see how much more comfortable we had become. Despite the exhaustion, I think this was a fitting project to end the course with.

## Graziano
I believe that this project felt like the moment when everything from the previous assignments came together, and it showed me how well the concepts and come together to resolve issues in the real world. The silent states made me rethink Viterbi, Forward, Backward and Baum-Welch, because I could no longer assume that every step uses up one residue. The Questions to Consider helped me again to understand the algorithm and bring the meaning to the pseudocode that was being built by the team. As always, teamwork was a big part of this process. Designing the pseudocode together before writing any code gave us a shared plan, and meeting at set times let us work through problems as a group instead of getting stuck alone.

## Kailey
The project on profile HMMs was a difficult one because it surmounted the capabilities of my mind. The basis of profile HMMs utilized other algorithms that we have completed, and was reflected in the HMM.py script that was provided for us. Each step required a new set of steps and a new set of parameters. The best method forward to understanding this topic was creating multiple tests to debug and comprehend each step. If more time was allotted, our group would have appreciated the time to optimize the code and utilize a Python script to have separate tests for an organized repository.

This is a project that I would like to keep exploring as I hope to pursue a career in metagenomics. This would be useful in separating microorganisms genomes in a metagenomics dataset. As an overall reflection in the class and this is the last project, it has been a learning experience for this course. This project was a test of proficiency and planning rather than completion and mastery. This would be great to explore after the break.

# Generative AI Appendix

The appendix entry must contain:
Description of which generative AI was used and its version.
Claude Opus 5.5 

The entire prompt that was used to generate the content.
"Help me to understand what are the steps needed to be followed to organize the pseudocode for ProfileHMM and what are the steps are used to implement the algorithm".

An explanation of how it was used .
We used the language model to guide us on the process of understanding the mathematical calculcations behind the model and how to implement it in python. 

A justification for why generative AI was used.
It provides different explanation and also different examples of how to use the algorithm in bioinformatics.

Aamna: I used ChatGPT to better understand the provided pseudocode and troubleshoot errors during our group coding sessions. It was particularly helpful in identifying compatibility issues with the provided HMM class and discussing how to accommodate silent states. I also used it to review our final implementation and README and help refine my reflection.