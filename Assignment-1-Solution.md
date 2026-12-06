# UCS751: Modeling and Simulation — Assignment 1 (Solution)

**Name:** Jayant Batra  **Roll No.:** _<roll number>_

---

## Question 1: Single-Server Queue (FIFO) — Hand Simulation

### (a) Simulation table

Arrival time = previous arrival + IAT. Service start = max(arrival, previous service end).

| Cust | IAT | Arrival | Service | Start | End | Wait in Queue | Time in System | Server Idle (before this cust.) |
|---|---|---|---|---|---|---|---|---|
| 1 | — | 0  | 4 | 0  | 4  | 0 | 4 | 0 |
| 2 | 3 | 3  | 5 | 4  | 9  | 1 | 6 | 0 |
| 3 | 2 | 5  | 3 | 9  | 12 | 4 | 7 | 0 |
| 4 | 5 | 10 | 2 | 12 | 14 | 2 | 4 | 0 |
| 5 | 1 | 11 | 6 | 14 | 20 | 3 | 9 | 0 |
| 6 | 4 | 15 | 3 | 20 | 23 | 5 | 8 | 0 |
| 7 | 6 | 21 | 4 | 23 | 27 | 2 | 6 | 0 |
| 8 | 2 | 23 | 3 | 27 | 30 | 4 | 7 | 0 |
| **Total** | | | **30** | | | **21** | **51** | **0** |

### (b) Performance measures

- Average waiting time in queue = 21 / 8 = **2.625 min**
- P(customer waits) = 7 / 8 = **0.875** (only customer 1 does not wait)
- Average time in system = 51 / 8 = **6.375 min** (check: 2.625 + avg service 3.75 = 6.375)
- Server utilisation ρ = busy time / total time = 30 / 30 = **1.0 (100%)** — the server is never idle from t = 0 to t = 30.

(Extra: time-weighted mean queue length Lq = ∫Q(t)dt / T = 21 / 30 = 0.7 customers.)

### (c) Why mean queue length must be time-weighted

Queue length Q(t) is a piecewise-constant function of time; it only changes at events, and events are not equally spaced. A simple average of Q over events gives equal weight to a state that lasted 0.1 min and one that lasted 10 min, which is biased (it depends on how often events happen, not how long states last). The correct definition is

  L̄q = (1/T) ∫₀ᵀ Q(t) dt = (1/T) Σ Qᵢ · (tᵢ₊₁ − tᵢ),

i.e. each queue length is weighted by the time it persisted. In a DES this is done by accumulating the "area under Q(t)" at every event (Q × time since last event). This is also what makes Little's law (Lq = λWq) hold.

---

## Question 2: LCG X(n+1) = (9·X(n) + 5) mod 16, X(0) = 3

### (a) Hull–Dobell Theorem (a = 9, c = 5, m = 16)

1. **c and m are relatively prime:** gcd(5, 16) = 1 ✔
2. **a − 1 is divisible by every prime factor of m:** m = 16 = 2⁴, only prime factor is 2; a − 1 = 8, divisible by 2 ✔
3. **If 4 divides m, then 4 divides a − 1:** 4 | 16, and 8 is divisible by 4 ✔

All three hold ⇒ **full period m = 16**.
(Verified: sequence from X₀ = 3 is 0, 5, 2, 7, 4, 9, 6, 11, 8, 13, 10, 15, 12, 1, 14, 3 — all 16 values before repeating.)

### (b) First 8 random numbers, R(n) = X(n)/16

| n | X(n) = (9X(n−1)+5) mod 16 | R(n) |
|---|---|---|
| 1 | (27+5) mod 16 = 0   | 0.0000 |
| 2 | (0+5) mod 16 = 5    | 0.3125 |
| 3 | (45+5) mod 16 = 2   | 0.1250 |
| 4 | (18+5) mod 16 = 7   | 0.4375 |
| 5 | (63+5) mod 16 = 4   | 0.2500 |
| 6 | (36+5) mod 16 = 9   | 0.5625 |
| 7 | (81+5) mod 16 = 6   | 0.3750 |
| 8 | (54+5) mod 16 = 11  | 0.6875 |

### (c) KS test on R(1)–R(5), α = 0.05

- H₀: the numbers are uniformly distributed on [0, 1]. H₁: they are not.
- Sorted: 0.0000, 0.1250, 0.2500, 0.3125, 0.4375 (N = 5)

| i | R(i) | i/N | i/N − R(i) | R(i) − (i−1)/N |
|---|---|---|---|---|
| 1 | 0.0000 | 0.2 | 0.2000 | 0.0000 |
| 2 | 0.1250 | 0.4 | 0.2750 | −0.0750 |
| 3 | 0.2500 | 0.6 | 0.3500 | −0.1500 |
| 4 | 0.3125 | 0.8 | 0.4875 | −0.2875 |
| 5 | 0.4375 | 1.0 | **0.5625** | −0.3625 |

D⁺ = 0.5625, D⁻ = 0 (all negative/zero) ⇒ **D = 0.5625**.
Since D = 0.5625 < D₀.₀₅ = 0.565, **we fail to reject H₀** — no evidence of non-uniformity at 5%. Note it is a borderline pass: all five values lie below 0.44, so with a slightly larger sample this would likely be rejected.

### (d) Why 1-D uniformity is not enough (RANDU)

Chi-square and KS tests only check the marginal distribution of single numbers. They say nothing about correlation between successive numbers. When numbers are used in tuples (points in 2-D/3-D, or several variates per event), the tuples must be uniform in the k-dimensional cube too. All LCGs place k-tuples on a limited number of parallel hyperplanes (Marsaglia's result). IBM's **RANDU**, Xₙ₊₁ = 65539·Xₙ mod 2³¹, is uniform in 1-D, but because 65539 = 2¹⁶ + 3 it satisfies Xₙ₊₂ = 6Xₙ₊₁ − 9Xₙ (mod 2³¹), so all consecutive triples fall on just **15 planes** in the unit cube. 3-D Monte Carlo results that used it (widely in the 1960s–70s) were therefore wrong. Multi-dimensional tests (serial test, spectral test, runs/autocorrelation tests) are needed.

---

## Question 3: Non-Uniform Random Variate Generation (U = 0.20, 0.75, 0.40, 0.85, 0.15)

### (a) Inverse transform — Exponential, mean 5 (λ = 0.2)

F(x) = 1 − e^(−λx). Set U = F(X): 1 − e^(−λX) = U ⇒ **X = −(1/λ) ln(1 − U) = −5 ln(1 − U)**.

| U | X = −5 ln(1 − U) |
|---|---|
| 0.20 | −5 ln(0.80) = **1.1157 min** |
| 0.75 | −5 ln(0.25) = **6.9315 min** |
| 0.40 | −5 ln(0.60) = **2.5541 min** |

(Since 1 − U is also U(0,1), X = −5 ln U is an equivalent form, giving 8.0472, 1.4384, 4.5815.)

### (b) Composition method

f(x) = 0.65·Uniform(2, 6) + 0.35·Exp(mean 10).
Step 1: U(4) = 0.85 picks the component: U ≤ 0.65 → standard; U > 0.65 → complex. Here 0.85 > 0.65 ⇒ **complex ticket (Exponential, mean 10)**.
Step 2: generate from it with U(5) = 0.15: X = −10 ln(1 − 0.15) = −10 ln(0.85) = **1.6252 min**.
(If the alternate form −10 ln U is used: −10 ln 0.15 = 18.9712 min.)

### (c) Acceptance–rejection for f(x) = 3x², 0 ≤ x ≤ 1, proposal g(x) = 1

Tightest constant: c = max f(x)/g(x) = max 3x² = **3** (at x = 1).

Algorithm:
1. Generate Y ~ U(0,1) (from g) and U ~ U(0,1).
2. If U ≤ f(Y)/(c·g(Y)) = 3Y²/3 = **Y²**, accept X = Y; otherwise reject and go to step 1.

Acceptance probability = 1/c = 1/3, so the expected number of trials per accepted variate = c = **3**. Each trial uses 2 uniforms, so the expected number of uniform random numbers per accepted variate = **2c = 6**.

(Applying it to the given stream: (Y, U) = (0.20, 0.75): 0.04 < 0.75 → reject; (0.40, 0.85): 0.16 < 0.85 → reject. No variate is accepted from these pairs, which is expected because 2/3 of trials are rejected.)

---

## Question 4: Petri Nets and Cellular Automata

### (a) Mutual exclusion Petri net

PN = (P, T, F, W, M₀):
- **P** = {p₁ = A_idle, p₂ = A_cs, p₃ = mutex, p₄ = B_idle, p₅ = B_cs}
- **T** = {t₁ = A_enter, t₂ = A_exit, t₃ = B_enter, t₄ = B_exit}
- **F** = {(p₁,t₁), (p₃,t₁), (t₁,p₂), (p₂,t₂), (t₂,p₁), (t₂,p₃), (p₄,t₃), (p₃,t₃), (t₃,p₅), (p₅,t₄), (t₄,p₄), (t₄,p₃)}
- **W**(f) = 1 for every arc f ∈ F
- **M₀** = (1, 0, 1, 1, 0) — both processes idle, mutex free.

Incidence matrix A = Post − Pre (rows = places, columns = transitions):

|        | t₁ | t₂ | t₃ | t₄ |
|---|---|---|---|---|
| A_idle | −1 | +1 | 0 | 0 |
| A_cs   | +1 | −1 | 0 | 0 |
| mutex  | −1 | +1 | −1 | +1 |
| B_idle | 0 | 0 | −1 | +1 |
| B_cs   | 0 | 0 | +1 | −1 |

**Place invariant:** take y = (0, 1, 1, 0, 1). Then yᵀA = (1−1, −1+1, −1+1, 1−1) = **0**, so y is a P-invariant: for every reachable marking M, yᵀM = yᵀM₀, i.e.

  M(A_cs) + M(mutex) + M(B_cs) = 0 + 1 + 0 = **1**.

Markings are non-negative integers, so M(A_cs) + M(B_cs) ≤ 1 in every reachable marking. Hence A and B can **never be in their critical sections at the same time**. (Other invariants: A_idle + A_cs = 1 and B_idle + B_cs = 1.)

### (b) State-space explosion: Petri nets vs DFAs

A DFA needs one explicit state for every combination of the component states. For n processes with k local states each, the product DFA has up to kⁿ states (exponential). A Petri net represents each process's local state with its own places and the global state is a distributed marking, so the **model size grows linearly** (≈ n·k places and transitions). Concurrency, independence and synchronisation are modelled directly (transitions fire independently unless they share places), so there is no need to enumerate interleavings. (Reachability analysis can still be exponential, but the model itself stays compact.)

### (c) Rule 90 on a 9-cell periodic grid

s(i, t+1) = s(i−1, t) XOR s(i+1, t):

| t | cells 0–8 |
|---|---|
| 0 | 0 0 0 0 1 0 0 0 0 |
| 1 | 0 0 0 1 0 1 0 0 0 |
| 2 | 0 0 1 0 0 0 1 0 0 |
| 3 | 0 1 0 1 0 1 0 1 0 |

(This is the start of the Sierpiński-triangle pattern.)

**Double-buffering:** all cells must update simultaneously from the time-t values. If one array is updated in place from left to right, cell i would read the already-updated cell i−1 (time t+1) instead of its time-t value, which gives a different (wrong, order-dependent) result. So the new state is written into a second array computed only from the old array, and the two arrays are swapped after each step.

---

## Question 5: Experiment Design, Steady State, PERT and Variance Reduction

### (a) Number of runs

Half-width h = z·s/√n ⇒ n = (z·s/h)² = (1.96 × 620 / 80)² = (15.19)² = 230.74 ⇒ **n = 231 runs** in total (i.e. 191 more runs after the 40 pilot runs).

**Square-root law:** the half-width falls as 1/√n. To halve the error you need 4× as many runs; one more decimal digit of precision needs 100× runs. Precision becomes expensive quickly, which is why variance reduction techniques matter.

### (b) Terminating vs steady-state simulation

- **Terminating:** has a natural start and end event (e.g. a bank open 9–5, a project until completion). Initial conditions are part of the system; results are averaged over independent replications.
- **Steady-state (non-terminating):** we want long-run behaviour that does not depend on the start state (e.g. a 24×7 network). The empty-and-idle start creates **initialisation bias** (warm-up transient).

**Replication–Deletion:** run n independent replications, delete the first d observations (warm-up, found e.g. with Welch's method) from each, and average the rest; replications give independent estimates for a confidence interval.
**Batch Means:** do one long run, delete the warm-up once, split the rest into k batches, and use the batch averages as approximately independent observations.
**Trade-off:** replication–deletion gives truly independent samples but wastes a warm-up period in every replication; batch means pays the warm-up only once (more efficient), but the batch means are correlated unless the batches are large enough, which can make the confidence interval too narrow.

### (c) Merge-event bias, Monte Carlo and CRN

**Merge-event bias:** classical PERT takes the single critical path using expected activity times and reports E[project time] ≈ length of that path. At a merge node, the start time is the **max** of several incoming paths, and E[max(X, Y)] ≥ max(E[X], E[Y]). A near-critical path can turn out longer in a given realisation, so PERT systematically **underestimates** the expected completion time (and overstates the probability of finishing on time). **Monte Carlo** samples all activity durations, computes the actual max at each merge node in each run, and builds the empirical distribution of completion time, so the bias is removed and criticality indices for each path are obtained.

**CRN with synchronised streams:** to compare two (s, S) policies we estimate the difference in mean cost. Var(X₁ − X₂) = Var(X₁) + Var(X₂) − 2Cov(X₁, X₂), so giving both policies the **same** random demands and lead times creates positive correlation and reduces the variance of the difference. This only works if the same random number is used for the same purpose in both runs. The two policies place different numbers of orders, so with a single shared stream the numbers drift out of alignment (an order in policy 1 uses a number that is a demand in policy 2), the correlation is lost, and it can even increase the variance. A **separate dedicated stream for each random source** (demand sizes, inter-demand times, lead times) keeps them synchronised, so the observed difference is due to the policies and not to random noise.
