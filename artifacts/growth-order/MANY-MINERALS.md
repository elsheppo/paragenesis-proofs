# Six minerals are different from five

**Status: proof written, under review. Not machine-checked. The tools are standard, so the result may already be known in another field's language.**

[COMPLEMENTS](COMPLEMENTS.md) shows that two opposite histories can fool any fixed list of continuous measurements. That is for two minerals, A and B. What happens with more?

Take $q$ minerals. A **history** says which mineral was deposited at each moment of a total dose $M$. Relabelling the minerals by a permutation that moves every one of them gives a history that differs from the first at every moment. Take a group $G$ of $q$ relabellings in which exactly one member sends any given mineral to any other. A history then has $q$ versions, and any two of them disagree at every moment.

Let an instrument return $d$ numbers that vary continuously with the history, and allow at most $N=d(q-1)$ switches.

## Theorem

1. **If $q$ is a power of a prime** (2, 3, 4, 5, 7, 8, 9, ...), there is a group $G$ for which every such instrument is fooled. Some history has all $q$ versions giving the same $d$ readings.
2. **If $q$ is not a power of a prime** (6, 10, 12, ...), then for every such $G$ there is an instrument that is never fooled. No history has all $q$ versions giving the same readings.

For $q=2$, part 1 is the earlier result, with $N=d$.

## The space of histories

Let $H$ be the step functions $[0,M]\to\{1,\dots,q\}$ with at most $N$ switches, up to measure zero, with distance equal to the dose on which two of them disagree. For each word $c_0c_1\dots c_m$ with neighbours different and $m\le N$, the histories that deposit those minerals in that order with positive doses form an open simplex of dimension $m$. Letting a dose shrink to zero and merging equal neighbours lands on a shorter word. So $H$ is a finite cell complex of dimension $N$. $G$ permutes the cells. A relabelling that is not the identity changes every letter, so it fixes no cell and no history. The action is free.

Write $W$ for the vectors in $\mathbb R^G$ whose entries sum to zero, with $G$ permuting the entries. $W^d$ has dimension $d(q-1)=N$ and its unit sphere $S(W^d)$ has dimension $N-1$.

**Translation.** An instrument $F:H\to\mathbb R^d$ is never fooled exactly when the readings $(F(g^{-1}h))_{g\in G}$, minus their average, are never all zero. After scaling, that is a continuous map $H\to S(W^d)$ that respects $G$. Conversely, given such a map $\varphi$, let $F(h)$ be the entry of $\varphi(h)$ at the identity. If all versions of $h$ gave the same reading, every entry of $\varphi(h)$ would be equal. They sum to zero, so $\varphi(h)=0$, which is not on the sphere. So the question is whether a $G$-map $H\to S(W^d)$ exists.

## Part 1

Let $q=p^r$ and $G=(\mathbb Z/p)^r$ acting on itself by translation. Let $K$ be the join of $N+1$ copies of the $q$-point set $G$. A point of $K$ is a list of $N+1$ non-negative doses adding to one, with a mineral for each positive dose. Reading it in order gives a continuous $G$-map $K\to H$. $K$ is $(N-1)$-connected and $G$ acts freely on it. A $G$-map $H\to S(W^d)$ would give a $G$-map $K\to S(W^d)$. The target is a sphere of dimension $N-1$ with no point fixed by all of $G$. Volovikov's theorem (1996) rules this out for elementary abelian $p$-groups. For $r=1$ it is Dold's theorem.

## Part 2

$H$ has dimension $N$ and the sphere is $(N-2)$-connected, so a $G$-map exists on the part of $H$ of dimension $N-1$. One obstruction to finishing remains, a class $o\in H^N_G(H;\pi_{N-1}(S(W^d)))$. It does not depend on choices, being the first one. (Here $N-1\ge4$, so there is no trouble with the fundamental group.)

For a prime $p$ dividing $q$ let $P\le G$ be a Sylow $p$-subgroup. Since $q$ is not a prime power, $P$ is smaller than $G$ and has more than one orbit on the $q$ minerals. Then $W$ contains a non-zero vector that $P$ leaves alone, constant on each orbit. Sending all of $H$ to that single point is a $P$-map to the sphere. So the obstruction vanishes when only $P$ is considered. Restricting to $P$ and transferring back multiplies by $[G:P]$, so $[G:P]\,o=0$. The numbers $[G:P]$, over all primes dividing $q$, have no common factor. Therefore $o=0$ and the $G$-map exists. $\square$

The transfer step is the argument Özaydin used in 1987 to show that the topological Tverberg method stops at prime powers.

## What it does and does not say

- It is about ideal histories and ideal instruments. The instrument in part 2 exists. Nothing here builds it or says it is simple.
- "Continuous" matters. A list that jumps when a layer vanishes is outside the theorem.
- Part 2 concerns exactly $d(q-1)$ switches. Whether more switches bring the ambiguity back for six minerals is open here.
- Part 2 defeats each such group of relabellings one at a time. It does not say one instrument defeats every family of $q$ everywhere-different histories.

## Closest known work

Necklace splitting (Alon, 1987) is the same topology for additive measurements, where a counting trick extends the answer to every $q$. The trick needs additivity. Consensus division with non-additive valuations and envy-free division (Avvakumov and Karasev; Panina and Živaljević) meet the same prime-power wall. A specialist may call this a corollary.
