# Bounded operators of cyclic phases on spaced sets

For the matrix of phases at differences of selected exponents, **any constant upper bound on the operator norm** would suffice for growth if the diagonal stays bounded away from zero. There is no prescribed rounding matrix or parity prediction in this test. We use the loss of sign information after erasing a few positions. This first puts most of the squared mass close to half-integers. A second erasure argument eliminates that possibility.

## A shift test

Use an odd prime $p$, $n=\lceil\log_2 p\rceil$ and $x$ of order at least $n$. Write $k$ for the least even integer at least the base-two logarithm of the number of distinct binary sums of $1,x,\ldots,x^{n-1}$. For fixed $0<\delta<1$ choose a uniform $k$-set $S$ in $[0,n)$ with all gaps greater than $g=\lfloor(1-\delta)n/k\rfloor$, either on the line or including the wraparound gap. We use the sparse regime $k\to\infty$, $k=o(n)$. Success means that signs $`e_t\in\{\pm1\}`$ on $S$ give both zero sum of signs and zero signed sum of the powers modulo $p$.

For $u\in\mathbb F_p$ let $\langle u/p\rangle$ be the representative modulo one in $(-1/2,1/2)$. Define

~~~math
          F_S(a)=\left(\left\langle\frac{a x^{t-s}}p\right\rangle
                                                \right)_{s,t\in S}.
~~~

Take the [sequence forced by failure of uniform exponential growth](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#a-single-coefficient-in-the-prime-cycle). The probability of success is $e^{-o(k)}$. On this sequence, for each $C,\epsilon>0$ and every $a$ with $|\langle a/p\rangle|\ge\epsilon$,

~~~math
          \boxed{\displaystyle
          \Pr\left(\|F_S(a)\|_{2\to2}\le C
                   \ \middle|\ S\text{ successful}\right)
                       \le e^{-c k}.}                                 \tag{1}
~~~

The constant $c>0$ is uniform over such $a$. Thus one can offer a list of $e^{o(k)}$ choices of $a$ fixed before sampling and use the best of them.

It would suffice to find, at all sufficiently sparse eligible inputs, a choice from such a list giving $`\|F_S(a)\|_{2\to2}\le C`$ on all but an exponentially small fraction of spaced sets. The exceptional fraction can be taken over the original sampling law. The required upper bound remains open.

## A more general statement

Before sampling, at each possible site $s$ fix any finite list of frequencies $c_{s,j}\in\mathbb F_p$. Allow also a fixed list of frequencies with no anchor. Use rows with $s\in S$ together with all unanchored rows. For any row $r$ with frequency $c_r$, set

~~~math
                 E_{rt}=\left\langle c_r x^t/p\right\rangle
                                    \qquad(t\in S).
~~~

Under the same hypotheses, for fixed $C,\epsilon>0$,

~~~math
   \boxed{\displaystyle
     \Pr\left(\|E\|_{2\to2}\le C,\quad
                 \|E\|_{\rm F}^2\ge\epsilon k
                   \ \middle|\ S\text{ successful}\right)
                           \le e^{-\Omega(k)} .}                     \tag{2}
~~~

The squared Frobenius norm is the sum of the squared entries. The estimate is uniform over the lists, with no bound on their lengths. Taking a single frequency $a x^{-s}$ per anchor gives (1) from the diagonal alone.

The proof uses the fact that $Ee$ is integral on every successful signing. Thus it also works for an arbitrary fixed array of real rows indexed in this way, with entries in $[-1/2,1/2]$, if the event in (2) additionally requires a successful signing $e$ for which $Ee$ is integral.

## Near half-integers

Suppose (2) fails. On a subsequence there is a family of relative size $e^{-o(k)}$ among all spaced sets satisfying both norm conditions and success. Fix one witnessing signing on each set. Take a uniform member $S$ of this family and its chosen signs $e$.

By the [conditional sign entropy after erasure](correcting-a-random-signed-set-with-all-gaps-protected.md#conditional-sign-entropy) we may take a further subsequence and a uniform subset $J$ of $j=k-o(k)$ sites of $S$ with

~~~math
                        \mathsf H(e|_J\mid J)=j\ln 2-o(k).
~~~

Indeed one takes the suffix in a uniformly random order and lets the fixed tolerances decrease sufficiently slowly. The same comparison holds on the line using the [line spacing count and weights](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#concentration-of-the-positions).

Let $E_J$ use just the columns of $J$, the rows anchored in $J$ and all unanchored rows. This submatrix is known from $J$ alone. It has operator norm at most $C$. The omitted columns of $E$ applied to the omitted signs have norm at most $C\sqrt{k-j}$. Consequently given $J$, the actual suffix signs lie in

~~~math
           U_J=\{u\in\{\pm1\}^J:
              \mathop{\rm dist}(E_J u,\mathbb Z^{h_J})
                             \le C\sqrt{k-j}\},
~~~

where $h_J$ is the number of rows and distance is Euclidean. Thus $\mathbb E\ln(2^j/|U_J|)=o(k)$. For independent fair signs $\sigma$ on $J$ the mean Hamming distance from $U_J$, conditional on $J$, is at most $\sqrt{(j/2)\ln(2^j/|U_J|)}$. This follows from the bounded differences lower tail at zero, since changing one sign costs at most one. The unconditional mean is therefore $o(k)$ by Jensen. A change of $l$ signs alters the matrix output by at most $2C\sqrt l$. It follows that

~~~math
          \mathbb E\mathop{\rm dist}
                     (E_J\sigma,\mathbb Z^{h_J})^2=o(k).              \tag{3}
~~~

We turn (3) into an entrywise estimate. Write $B_{rt}$ for a nearest integer to $2E_{rt}$ with ties towards zero and $d_{rt}=|2E_{rt}-B_{rt}|$. For a retained row $r$, put $D_r=\sum_{t\in J}d_{rt}^2$. Each $D_r\le4C^2$ by the row norm. Conditional on $J$,

~~~math
 \begin{aligned}
   \pi^2\mathbb E_\sigma\mathop{\rm dist}
                    ((E_J\sigma)_r,\mathbb Z)^2
      &\ge \mathbb E_\sigma\sin^2(\pi(E_J\sigma)_r)
      \\ &=\frac{1-(-1)^{\sum_{t\in J} B_{rt}}
                                  \prod_{t\in J}\cos(\pi d_{rt})}{2}.
 \end{aligned}                                                       \tag{4}
~~~

All factors in the product are nonnegative and $\cos(\pi d)\le e^{-2d^2}$ on $[0,1/2]$, by the sine chord bound. The last expression is at least $(1-e^{-2D_r})/2\gg_C D_r$, and at least $1/2$ for every odd row sum.

Returning to the full $E$ loses only $o(k)$ in expectation. Indeed the omitted columns have total squared mass at most $C^2(k-j)$, and the rows at omitted anchors have expected squared mass at most $(1-j/k)C^2 k$ because $J$ is conditionally uniform and $`\|E\|_{\rm F}^2\le C^2 k`$. Use $d_{rt}^2\le4E_{rt}^2$ and $\mathbf1_{B_{rt}\ne0}\le16E_{rt}^2$. In particular a parity can change only at a cost of at least one omitted nonzero incidence. Equations (3) and (4) give

~~~math
           \mathbb E\sum_{r,t}d_{rt}^2=o(k),\qquad
           \mathbb E\#\{r:\textstyle\sum_{t\in S} B_{rt}
                                      \text{ odd}\}=o(k).              \tag{5}
~~~

Call each nonzero entry of $B$ an incidence. All are $\pm1$, and every row and column has at most $D=\max(1,\lceil16C^2\rceil)$ incidences. Since $4E_{rt}^2\le2d_{rt}^2+2B_{rt}^2$, by restricting to a subfamily still of relative size $e^{-o(k)}$ we have at least $\epsilon k$ incidences and only $o(k)$ odd rows on each set.

## Erasing incidences

The next argument is purely combinatorial. It rules out the last family in (5) even if an unbounded number of candidate rows is available. All incidences are fixed on the ambient positions before sampling. Selection determines which rows and columns are present.

In each nonempty even row, at most one incidence can be at the anchor itself. The odd rows account for $o(k)$ incidences. Thus at least $\epsilon k/3$ incidences have their column different from the anchor or no anchor at all. Split $S$ uniformly into $A,M$ of sizes $a=k/2$ and $k-a$. Keep the rows anchored in $A$ and all unanchored rows. In expectation at least $\epsilon k/12$ incidences are in the kept rows and columns in $M$, since an anchor and a different column have probability at least $1/4$ of landing on the required sides. The total is at most $Dk$, so for at least a fixed positive fraction of splits there are at least $\epsilon k/24$ such incidences.

For a split of this kind consider all $n$ possible columns against the kept rows. Ignore every column with more than $D$ incidences in these rows. None of the sampled columns are lost. Now the total ambient incidence count is at most $Dn$. Ignore also any row having more than $Ln/k$ remaining ambient incidences, for a sufficiently large constant $L$. This removes at most $Dk/L$ rows, hence at most $D^2k/L$ sampled incidences. Both trimmings depend only on $A$. In particular at least $\epsilon k/48$ incidences in $M$ survive, and each remaining row sees at most $Ln/k$ ambient columns.

Next erase $t=\lfloor\eta k\rfloor$ uniform columns of $M$, for a small fixed $\eta>0$. For each surviving incidence in $M$, the chance its column is erased and no other column of its row is erased is at least

~~~math
                \frac t{k-a}\left(1-\frac{(D-1)(t-1)}{k-a-1}\right)
                          \ge\frac{t}{2(k-a)} .
~~~

Restrict to initially even rows, losing only $o(k)$ incidences. Every counted erasure makes the retained row odd. Since each column is counted at most $D$ times, in expectation at least $c_1 t$ erased columns meet a row now odd. This happens for at least $c_1 t/2$ columns for a fixed positive fraction of all erasures. Here $c_1>0$ depends only on $C,\epsilon$.

Given the retained set of $k-t$ columns and the marked subset $A$, we know all the trimmings and the rows now odd. There are at most $Dt+o(k)$ such rows because each removed column alters at most $D$ parities. Their union among the allowed ambient columns has size at most $2DL\eta n$ eventually. To complete the set, at least $c_1t/2$ of the $t$ missing columns must come from this union. Among all $\binom nt$ choices the qualifying fraction is at most

~~~math
                      2^t(2DL\eta)^{c_1t/2} .                        \tag{6}
~~~

Indeed expose a uniformly ordered sample without replacement and sum over which draws are required to hit the union.

Write $L_b$ for the number of spaced $b$-sets with the original gap constraint. The number of qualifying triples of set, split and erasure is at least

~~~math
                  e^{-o(k)} L_k\binom ka\binom{k-a}t .
~~~

The completion bound gives an upper bound of

~~~math
                  L_{k-t}\binom{k-t}a\binom nt\,
                        2^t(2DL\eta)^{c_1t/2}.
~~~

After canceling the choices for $A$, the ratio of the unsigned counts is bounded by

~~~math
          \frac{L_{k-t}\binom nt}{L_k\binom kt}\le e^{O_\delta(t)} .
~~~

Indeed $(k-t)!L_{k-t}/(k!L_k)\le n^{-t} e^{O_\delta(t)}$ by the [two spacing formulas](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#concentration-of-the-positions). Each dropped factor in the falling factorial is at least $\delta n/2$, and each surviving factor increases by a ratio at most $1+2gt/(\delta n)$. This proves the ratio bound. Now choose $\eta$ sufficiently small that (6) outweighs the entire ratio by a factor exponential in $t$. This contradicts the lower count and proves (2).

## One Fourier upper bound that would suffice

For the shift matrix in (1) one can work with a single trigonometric polynomial. Put $f(d)=\langle a x^d/p\rangle$ and take any coefficients $b_d$ at the missing differences $0<|d|\le g$. Define

~~~math
           P(\theta)=f(0)+
             \sum_{g<|d|\lt n} f(d)e^{2\pi i d\theta}
                       +\sum_{0<|d|\le g} b_d e^{2\pi i d\theta}.
~~~

If a trigonometric polynomial $Q$ of degree at most $g$ majorizes $|P|$ on the circle, then

~~~math
                      \|F_S(a)\|_{2\to2}\le\int_0^1 Q(\theta)\,d\theta
                              \qquad\text{for every allowed }S.      \tag{7}
~~~

Indeed write $U(\theta)=\sum_{s\in S}u_s e^{-2\pi i s\theta}$ and define $V$ likewise. The matrix pairing is $\int_0^1 P\overline U V$. Apply Cauchy–Schwarz with weight $Q$. Since all nonzero differences on $S$ exceed $g$ in absolute value, $`\int_0^1 Q|U|^2=\|u\|_2^2\int_0^1 Q`$, and similarly for $V$.

Consequently it would suffice to find such majorants of bounded mean with $|\langle a/p\rangle|$ bounded below, for all the sufficiently sparse inputs under consideration. The gap leaves the first $g$ coefficients in each direction completely free. The proof of (7) imposes no condition on their size. Existence of these majorants remains open.
