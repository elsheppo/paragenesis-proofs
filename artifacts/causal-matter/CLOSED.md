# When the generator already knows the entire law

The [feedback transition](FEEDBACK.md) is an information lower bound for *fresh* contacts with no rate readout. A closed simulation with known ingredients is a distinct question. In that setting the [section entropy bound](SECTIONS.md) is unconditional for full initial pixels. A single tiny query requires a different argument.

## Strong memory alone is insufficient

Take two rails with a single conserved tracer. Its initial rail $V_0$ is fair. At station i choose a fresh fair orientation $S_i$, independently reset the rail with probability $\rho$, and otherwise send the tracer to $V_{i-1}\oplus S_i$. On reset choose the new rail fairly. Each station has one reserved reporting packet that solidifies on the chosen side, leaving its complementary side empty. The tracer remains distinct. After passage, an irreversible shutter closes the station. This process can retain the parity of a million consecutive orientations with no loss when $\rho=0$.

There is a constant-neighborhood inverse for every $\rho$. Generate all the $V_i$ as independent fair bits with stable addresses, and independently generate the reset flags. When there is no reset, define $S_i=V_{i-1}\oplus V_i$. On reset generate $S_i$ independently and take the reset result to be $V_i$. Given the incoming rail this is exactly the forward joint distribution by a bijection of the local fair choices. All stations can be inspected in any order. Only two neighboring values and local coins are needed. The polynomial tape argument in [CREATOR_COINS](CREATOR_COINS.md) gives a finite seed for a bounded number of such reads at any chosen positive tolerance. A dyadic reset rate can use fixed fair bits exactly in a binary field.

It would change the problem to specify an arbitrary external orientation array instead. Under that access model, two readings at distance d have parity correlation $(1-\rho)^d$ with the specified interval parity. Against a uniform distribution over input arrays the correlation of an algorithm on runs missing even one interval entry vanishes by flipping an uninspected bit. Hence any uniformly accurate sampler must inspect at least $d((1-\rho)^d-2\varepsilon)_+$ entries in expectation for some array, including preprocessing. Reusing this argument when the generator chooses the orientations would be invalid.

## A fixed-law obstruction for one terminal read

We can also prove a worst-case theorem without *any* unknown numerical parameter, geometry input, sample-only boundary or long transcript. The price is a very permissive class of physical dynamics. It admits an irreversible cascade controlled by a programmable local machine running for a very long physical time. This is an outer limit on the class that a general theorem can cover. It supplies no lower bound for short passive diffusion. This section is a mathematical construction, with no numerical timing claim.

Fix a universal discrete word machine with a finite instruction set, $\Theta(\log m)$-bit words, discrete deterministic arithmetic and access to independent fair random words. Require that each elementary instruction can itself be simulated in polynomial time and space in the word length. A repeated address to the same private random tape returns the same value. Programs may be nonuniform. Count **every** bit of program and precomputed advice as S, and charge all instance-dependent preparation and the first read as T machine steps. A word instruction may read a constant number of words, including random words. No instruction contains an oracle for the answer. A simulator running on another convention with polynomially more powerful unit operations needs a fresh lower bound.

Set $m=2^b$ and $d=b-\lceil\log_2 b\rceil>0$. The charge carries b fair activation bits giving a uniform integer $J\in[0,m)$. For a schedule threshold $h\in[0,m]$, ignition occurs iff $J\ge h$, with probability $p=(m-h)/m$. On ignition, m paired stores deposit a deterministic word $Y_m\in[0,m)^m$. At station i put $(Y_m(i),m-1-Y_m(i))$ packets on its two sides and latch the result. On inactivity keep $(0,m-1)$. A local query reports the ignition bit and one deposit. The activation rule and program generating $Y_m$ are fixed and known to the simulator. One can fix h to a simple fraction of m or allow this integer schedule as a common input to both machines. For variable h, include its b+1 bits in the program length for the argument below. This additive cost disappears in the asymptotic result.

There is a **uniformly computable** choice of $Y_m$ such that every valid generator with TV error at most $\varepsilon$ satisfies
$$
 \frac{\mathbb E_{i,\mathrm{coins}}T_i}{m}+\frac{S}{md}
 \ \ge\ p-\varepsilon-\frac1b-\frac3d ,
$$
where i is uniform. Thus for $p\ge\varepsilon+\delta$ with constant $\delta>0$, some terminal read including its preparation requires $\Omega(m)$ expected work or the program plus advice requires $\Omega(m\log m)$ bits. For $p\le\varepsilon<1$ simply sample J conditional on inactivity. This valid branch has TV distance p from the full world even if the observer sees the generated activation bits. The comparison is joint over J and all answers. An externally chosen J would change the claim. Inactivity has a trivial constant local history after activation. The input draw costs $O(b/(1-\varepsilon))$ expected bit operations by rejection. This is a genuine probability boundary in the specified programmable class.

### Counting proof

For each S-bit program and index i simulate at most m steps. List the output symbols z for which the probability of reporting ignition **and** z by that time is at least $1/b$. There are at most b such symbols. For this program the number of possible words Y agreeing with the lists at k or more positions is at most
$$
 2^m b^k m^{m-k}.
$$
Choose $k=\lceil(S+3m)/d\rceil$. When $k>m$ the bad set is empty. Otherwise a union over the at most $2^S$ programs of length S removes a fraction at most $2^{-2m}$ of words. Even summing over $0\le S\le mb$ leaves a word for all sufficiently large m. Take the lexicographically first word remaining. Larger advice sizes already satisfy the inequality.

For this word, the average probability of a correct active report by m steps is less than $1/b+(S+3m)/(md)$. Slow runs contribute at most $\mathbb E T_i/m$ on average. Accuracy on each i requires probability at least $p-\varepsilon$ of a correct active report. Combining proves the claim. It allows a fresh random tape and even ignores order and balance requirements in the lower bound. Imposing those requirements can only restrict the simulator.

### How much physics did this construction assume?

The word is computable by enumerating candidate words, programs, indices and truncated random paths. One path reads $O(m)$ words, so exact probabilities use $O(m\log m)$ bits. A sparse memory list records the at most $O(m)$ accessed addresses and contents, including repeated random addresses. All enumerations reuse their workspaces. They take at most $2^{O(m\log m)}$ local steps with $O(m\log m)$ bits of auxiliary state. The simulation limit avoids a self-reference problem even for programs attempting to perform the same enumeration.

A local controller can realize the finite algorithm on a chain. Encode every work bit by which of two wells contains one packet. A single head with finite internal state reads that pair, transfers the packet for a bit flip, and moves one position. Store its state by the position of a distinct control token. A fixed universal program conducts the enumeration and then transfers the required number of output packets within each paired store before locking it. All internal transfers preserve packet totals. There are $O(m\log m)$ work pairs, which can be grouped as $O(\log m)$ registers per station, and m output pairs with $m-1$ packets each. This uses exact local controls, very long time and register capacity growing with scale. It does not establish that the packet kernel in [CREATOR](CREATOR.md) can perform that computation.

## Scope of the result

* A fully specified, violent threshold in a symmetric population can still be cheap. Sample the global count and evaluate the threshold.
* Continuous supply through an uncalibrated stochastic boundary has a sharp [finite-horizon transition](FEEDBACK.md) even with no unknown realization.
* A rich observation may itself demand a linear number of random bits. A programmable closed world can also impose a linear computational price for a single small observation.

A fixed, homogeneous, short-horizon local law on a three-dimensional network with lateral cycles and a linear lower bound for a single small query would be substantially stronger. Neither the sample-only theorem nor the counting construction proves that claim.
