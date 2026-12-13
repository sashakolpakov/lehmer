# What one large binary fiber forces on the common factors of its returns

Let $M$ be any finite set of $m$ distinct lattice sites in any number of variables. For a submask $B$ write $P_B=\sum_{v\in B}X^v$. For a primitive integral Laurent polynomial $G$ of logarithmic Mahler measure $s\ge0$, define

```math
 d_s=\sqrt{1-e^{-2s}},\qquad I(s)=\tfrac12\big((1+d_s)\ln(1+d_s)+(1-d_s)\ln(1-d_s)\big).
```

For independent fair bits the **largest** probability of any class of $P_B$ in the Laurent ring modulo $G$ over $\mathbb Q$ is at most $e^{-m I(s)}$. The estimate applies to the whole polynomial, with all its factors and multiplicities. In particular, if a binary family of density $a$ is constant modulo $G$, then $I(s)\le m^{-1}\ln(1/a)$. As this last quantity tends to zero, $s\le (1+o(1))m^{-1}\ln(1/a)$, since $I(s)=s+O(s^2)$ near zero.

## A peak bound that survives arbitrary gaps

First consider a primitive integral univariate modulus, trimmed of powers of the variable. If either end coefficient has magnitude greater than one, no nonzero signed Laurent word can vanish modulo it by Gauss's lemma. Otherwise normalize it to be monic with unit constant. The interval peak estimate uses a stable matrix $A$ with $|\det A|=e^{-s}$, $AA^{\mathsf T}\le1$, a vector $v$ and two transitions $z\mapsto Az\pm v$. The polynomial annihilates $A$. The density obtained by sending standard Gaussian density through the averaged transition is bounded pointwise by $e^{s-I(s)}$ times the standard Gaussian density. [Stable construction and one-step inequality](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber).

At a missing site apply only the transition $z\mapsto Az$. Its Gaussian density ratio is at most $e^s$ because $AA^{\mathsf T}\le1$. Positivity of every transition gives a bound of $e^{Ns-m I(s)}$ after a length-$`N`$ tape with $m$ occupied sites. A vector-sum atom of mass $p_0$ contributes $p_0 e^{Ns}$ times the standard Gaussian density **at the origin** as its own density at the center of that translated mixture component. The upper bound at the center is at most $e^{Ns-mI(s)}$ times the same density at the origin. This gives $p_0\le e^{-mI(s)}$. Algebraic residues map to vector sums, and passing from signs to bits is an affine change. Translation of the exponent mask handles negative sites. For $s=0$ the estimate is immediate.

For several variables substitute $(t,t^u,t^{u^2},\ldots)$ with $u\to\infty$. The finitely many input sites have distinct images eventually, and the specialized polynomial remains primitive because its support also projects injectively. Divisibility before specialization implies divisibility afterwards. Boyd–Lawton convergence gives convergence of the specialized measures to $s$. Indeed every fixed nonzero integer vector eventually has nonzero pairing with the substitution direction. Apply the univariate bound and take the limit. [Boyd–Lawton convergence, Theorem 1.1](https://arxiv.org/abs/2203.12259). The corresponding Shannon estimate and bounds from partial degree are discussed in the [curve entropy note](binary-entropy-on-curves-of-bounded-partial-degree.md).

## Many simultaneous returns at a single prime

Give the sites any evaluation in an additive group, in particular the reading $x^{i+Rj}$ on an $h$ by $k$ rectangle in $\mathbb F_p$. Fix one fiber $\mathcal A$ of density $a>0$. For any fixed distinct $B_0,B_1\in\mathcal A$ let $D=P_{B_1}-P_{B_0}$ have total degree at most $L$ after clearing its Laurent monomial. It has at most $2^L$ normalized primitive divisors up to Laurent units, since the sum of multiplicities of its nonconstant irreducible factors is at most $L$. For a uniform third word $B_2$ in the fiber,

```math
 \Pr\big(m(\gcd(D,P_{B_2}-P_{B_0}))\ge u\big)
       \le 2^L e^{-m I(u)}/a,\qquad u>0 .
```

Here $m(G)$ in a gcd expression denotes logarithmic Mahler measure, with gcds chosen primitive. For each candidate divisor of measure at least $u$, the event constrains the new word to a specified class. Conditioning on the fiber costs at most the factor $1/a$. This argument applies as well to a second pair with neither word in the first pair, by conditioning on one of its words.

Consequently one can choose a single list of $t$ distinct words in the fiber for which **every two distinct unordered pairs** of words have differences whose gcd has log measure less than $u$, whenever

```math
       \binom t2/|\mathcal A|+t^4\,2^L e^{-mI(u)}/a<1 ,
```

with $L$ a uniform degree bound for differences. Sample independently with replacement. The first term covers duplicate words. For two distinct pairs condition on the first pair being distinct, on its values and, for disjoint pairs, on one of the new words. The remaining random word has exactly the conditional estimate above. This handles pairs sharing a vertex as well.

Take $n=\lceil\log_2 p\rceil$, $h=\lfloor\sqrt n\rfloor$, $k=\lfloor n/h\rfloor$, $R=h$. The rectangle covers $m=hk=n-O(\sqrt n)$ ordinary sites and $L\le h+k-2$. If the full width has $Y_n=e^{o(n)}$ binary endpoints then a largest rectangle fiber has $a\ge1/Y_n$. For each fixed $u>0$ it contains at least $\lfloor\exp(m I(u)/5)\rfloor$ words with the preceding pairwise property, at every sufficiently large mark in this sequence. Alternatively, for just two collisions sharing a fixed initial word, one can take their common log measure to be $O((\ln Y_n+\sqrt n)/n)$ by the small-argument expansion of $I$. These gcds can equal one. The estimate does not guarantee a nonconstant common component through the marked point.

## An encoding in which all common polynomial factors can be excluded

Take $N=2^b\le n$ maximal and label the first $N$ ordinary power sites by the binary digits of their exponent. A submask $B$ now gives the multiaffine polynomial $P_B(X_0,\ldots,X_{b-1})$. Evaluating at $(x,x^2,\ldots,x^{2^{b-1}})$ recovers the ordinary sum exactly. For any fixed word $B_0$ and an unrestricted uniform word $B_1$, the support of $P_{B_1}-P_{B_0}$ is a uniform subset of the $N$ exponent sites, irrespective of $B_0$.

A factorization of a multiaffine polynomial into two nonconstant ordinary polynomials over $\mathbb C$ partitions the active variables between the factors: degrees in any variable add. On such a partition the support must be a Cartesian product, since each coefficient of the product comes from a unique pair of terms. This also covers a monomial factor. For a partition with $j,b-j$ variables the number of possible product supports is at most $2^{2^j+2^{b-j}}$. If a variable is missing, or all terms contain that variable, the support lies in one of two half cubes. For $b\ge2$ a union bound therefore gives, uniformly in $B_0$,

```math
 \Pr\left(\begin{array}{c}
 P_{B_1}-P_{B_0}\text{ fails to be absolutely irreducible}
 \\ \text{or fails to use both levels of every variable}
 \end{array}\right)\le (4N+2b)\,2^{-N/2}.
```

Here $2^j+2^{b-j}\le N/2+2$ for $1\le j<b$, and there are fewer than $N$ partitions. The zero and singleton cases are included in the failures. We can also require nonreciprocity. Once both levels of each variable occur, reciprocity requires the support to be invariant under complementing all the index bits. At most $2^{N/2}$ supports have this symmetry. Adding $2^{-N/2}$ to the failure bound excludes them.

If the resulting full-cube fiber has density $a$, conditioning again costs at most $1/a$. Two absolutely irreducible differences using both levels of every variable can be Laurent associates only up to sign, because their coordinate widths are all one and their nonzero coefficients are $\pm1$. For any fixed first difference and one new fixed word, at most two choices of the last word make the second difference equal to the first up to sign. Thus independent sampling inside the fiber gives a list of $t$ words with all pair differences absolutely irreducible, nonreciprocal and pairwise nonassociate if

```math
 t^2 (4N+2b+1)\,2^{-N/2}/a+2t^4/|\mathcal A|<1 .
```

The first term also excludes repeated words. At a mark with $\ln Y_n=o(n)$, a largest fiber satisfies $a\ge1/Y_n=e^{-o(N)}$ since $N>n/2$. One may take $t=\lfloor 2^{(1/4-\epsilon)N}\rfloor$ for each fixed $0<\epsilon<1/4$. All pair differences vanish at the same marked point in the prime torus, while no two share an algebraic component of codimension one over $\mathbb C$. After the univariate substitution $X_j=T^{2^j}$ they can acquire common factors. Controlling these specialized relations is still necessary for a uniform positive exponent in the cyclic group.
