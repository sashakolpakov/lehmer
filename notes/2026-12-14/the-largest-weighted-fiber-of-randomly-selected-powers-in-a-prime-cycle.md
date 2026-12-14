# The largest weighted fiber of randomly selected powers in a prime cycle

Let $p$ be prime. Sample $m$ positions independently and uniformly from $N$ consecutive powers of $g\in\mathbb F_p^\times$, with $`p^\kappa\le N\le\mathop{\mathrm{ord}}_p(g)`$ for a fixed $\kappa>0$. Write $a_1,\ldots,a_m$ for the sampled residues. Give a subset $S$ of positions weight $2^{-|S|}$. Let $W(y)$ be the total weight of **nonempty** subsets with sum $y$, and let $k(y)$ be the size of a smallest such subset, using $2^{-\infty}=0$ if there is none. Assume that $m\to\infty$ and $\lambda=(3/2)^m/p$ stays in a fixed compact subinterval of $(0,\infty)$. With probability tending to one the sampled sites are distinct and, simultaneously for every $y\in\mathbb F_p$,

```math
             W(y)=\lambda+2^{-k(y)}+O(e^{-m/2000}),\qquad
             \max_y W(y)=\lambda+\tfrac12+O(e^{-m/2000}).              \tag{1}
```

In particular, if $p\sim C(3/2)^m$, every nonempty fiber has weight at most one with probability tending to one for $C>2$. For $C<2$ the maximum exceeds one with probability tending to one. At $C=2$ the estimate gives convergence of the maximum to one. Each target of a subset of any fixed positive size $j$ has weight $\lambda+2^{-j}+O(e^{-m/2000})$. A separate selection at the end also enforces the cap when the empty subset counts, keeping at least $(\ln p-\ln\ln p-O(1))/\ln(3/2)$ actual power positions.

## Sampling laws and short signed sums

We prove (1) for independent samples from any common probability law $\nu$ on $\mathbb F_p$ such that

```math
              b=\max_{t\ne0}|\mathbb E_{a\sim\nu}e^{2\pi i ta/p}|=o(1/m).
```

The uniform law on the group satisfies this condition. For consecutive powers, Bourgain's incomplete exponential-sum theorem gives $b\le p^{-\eta}$ for some $\eta=\eta(\kappa)>0$, by using its exponent $\kappa/2$. A shift of the exponent interval scales the Fourier argument by a nonzero residue. [Bourgain, *Sum-Product Theorems and Applications*, Section 6, Theorem 1](https://beckassets.blob.core.windows.net/product/readingsample/147474/9780387370293_excerpt_001.pdf#page=18)

Write $r=250$, $b_0=\max(b,1/p)$, and take $D=\lceil(r+4)\ln p/\ln(1/b_0)\rceil$. Then $D=o(m)$ and $b^D\le p^{-r-4}$. For a matrix over $\mathbb F_p$ with $k$ rows, suppose that every nonzero linear combination of its rows has more than $D$ nonzero coordinates. Fourier inversion and independence give, for any prescribed joint value of the $k$ linear forms in the samples,

```math
                        \Pr(\text{joint value})\le p^{-k}+b^D .        \tag{2}
```

Indeed at each nonzero Fourier vector more than $D$ factors have absolute value at most $b$; all remaining factors have absolute value at most one. For a single signed sum on $j$ sites the bound $p^{-1}+b^j$ holds without a size restriction.

Put $l=\lfloor m/100\rfloor$, $m_0=m-l$, $s=\lceil m_0/25\rceil$. Split the sites into a prefix of $m_0$ and a suffix of $l$. Call a word light if its prefix has size less than $s$, irrespective of its suffix. With probability tending to one, every two light words have different sums, including the empty word. Their number is at most $\exp((0.99H_2(0.04)+0.01\ln 2+o(1))m)$, where $H_2(t)=-t\ln t-(1-t)\ln(1-t)$. Bound the total collision chance by the square of their count divided by $p$, plus the sum of $b^{|v|}$ over their **distinct** nonzero signed differences $v$. The former tends to zero because $2(0.99H_2(0.04)+0.01\ln2)<\ln(3/2)$. The latter is at most $(1+2b)^m-1=o(1)$. In particular the singleton sites are distinct and nonzero.

## Uniform control of heavy prefixes

Let $V(y)$ contain only the prefix subsets of size at least $s$, with the same weights. Its total $T$ over all residues is deterministic. We first show that with probability tending to one,

```math
                              \max_y V(y)\le e^{-0.001m}.                \tag{3}
```

Expand $\sum_y V(y)^r$ in ordered tuples of $r$ prefix indicators. For each resulting $r$-row matrix, if its row span contains a nonzero vector of support at most $D$, erase the corresponding columns. This operation strictly reduces the row rank on the remaining columns. Repeat until every nonzero vector in the remaining row span has support greater than $D$. The erased set $E$ has size at most $rD=o(m)$ and there are $\exp(o(m))$ possible sets $E$.

Select $k$ of the rows as a basis on the remaining columns, in at most $\binom rk$ ways. Once the samples in the erased columns are fixed, requiring that these $k$ original rows have value $y$ prescribes their values on the remaining columns. Equation (2) bounds the probability by $2p^{-k}$ since $k\le r$. Summing the weights of all possible pivot rows, including their entries in $E$, gives at most $(3/2)^{m_0k}$. For each other row there are at most $2^k$ Boolean possibilities outside $E$, since a $k$-dimensional span injects into some $k$ coordinates. Its entries on $E$ have at most $2^{|E|}$ choices. Its weight is at most $2^{-s}$. Overcounting by all possible erased sets and choices of basis yields

```math
  \mathbb E\sum_y V(y)^r\le p\exp(o(m))
       \left(\frac{(3/2)^{m_0}}p+2^{r+rD-s}\right)^r .               \tag{4}
```

The first term in parentheses is $\exp((-0.01\ln(3/2)+o(1))m)$ and the second is $\exp((-0.99(0.04)\ln2+o(1))m)$, which is smaller. Markov's inequality at the threshold in (3) gives a bound with exponential rate at most $\ln(3/2)-250(0.01\ln(3/2)-0.001)<-0.35$.

The same prefix masses are close to their mean outside a small exceptional set. Put $\delta=e^{-0.006m}$ and $`F=\{y:|V(y)-T/p|>\delta\}`$. With probability tending to one, $|F|\le e^{0.235m}$. Indeed the expected sum of squared deviations from $T/p$ equals the sum of weighted pair collision probabilities minus $T^2/p$. Pairs at distance greater than $D$ contribute excess at most $T^2b^D=o(1)$. For closer pairs, even summing over all prefix words and bounding the collision probability by one costs at most

```math
          (5/4)^{m_0}\sum_{j\le D}\binom{m_0}{j}(4/5)^j
                    =(5/4)^{m_0}\exp(o(m)).
```

At a differing position the sum of the two ordered-pair weights is one; at an agreeing position it is $5/4$. Multiplying the squared-deviation bound by $\delta^{-2}$ gives an upper bound for $\mathbb E|F|$ with exponential rate at most $0.99\ln(5/4)+0.012<0.233$. Markov's inequality proves the claim.

## Translating the exceptional set with the suffix

Condition on the prefix with both preceding bounds. For three suffix words $A,B,C$ consider the two row vectors $B-A,C-A$. If every nonzero linear combination has support greater than $D$, equation (2) gives the upper bound $2p^{-2}$ on any prescribed pair of differences. If the three suffix sums all belong to the same translate $y-F$, their two differences lie among at most $|F|^3$ prescribed pairs. Union bounding over the at most $8^l$ ordered triples costs

```math
                 2\cdot8^l |F|^3/p^2=o(1),
```

since $0.01\ln8+3(0.235)-2\ln(3/2)<-0.08$. We may therefore assume no such triple lands in any common translate.

Fix $y$ and consider all suffix words whose sums belong to $y-F$. If their pairwise Hamming distances are at most $D$, they lie in one ball of radius $D$ when the family is nonempty. Otherwise choose two members $A,B$ farther than $D$ apart. For every further member $C$, some nontrivial combination of $B-A,C-A$ vanishes outside at most $D$ positions. Its coefficient on $C-A$ must be nonzero, so on the remaining positions $C=A+t(B-A)$ for a scalar $t\in\mathbb F_p$. Some remaining position has $A_i\ne B_i$, and $`C_i\in\{0,1\}`$ forces $t=0$ or $1$. Consequently $C$ lies within distance $D$ of $A$ or $B$. Uniformly in $y$, at most $2\sum_{j\le D}\binom lj=\exp(o(m))$ suffix masks can encounter $F$.

Convolve the suffix weights with $V$. At target $y$ the suffix words missing $F$ have total absolute error from the constant prefix value $T/p$ at most $\delta(3/2)^l$. Every exceptional suffix word has weight at most one and error at most $e^{-0.001m}+T/p$. Both bounds together give $O(e^{-m/2000})$. The constant term is $(3/2)^l T/p=\lambda+O(e^{-m/2000})$: the omitted prefix subsets have total weight at most their count $\exp((0.99 H_2(0.04)+o(1))m)$. Thus uniformly in $y$, the words with heavy prefix contribute $\lambda+O(e^{-m/2000})$.

On the light-word injection event, a target has at most one nonempty light word. If its smallest nonempty word has size less than $s$, this word is light and its weight is exactly the spike in (1). Otherwise any light contribution and the proposed spike are both at most $2^{-s}$. This proves (1) on the joint good event. In particular the empty word has no competing light word at zero and $W(0)=\lambda+O(e^{-m/2000})$. The use of distinct signed differences and the erasure argument allow $b=o(1/m)$ throughout.

## Keeping the empty subset at the original prime

Fix $\kappa>0$. In every progression of $`p^\kappa\le N\le\mathop{\mathrm{ord}}_p(g)`$ consecutive powers at a sufficiently large prime $p$, one can select

```math
              m=\left\lfloor\frac{\ln p-\ln\ln p-6}{\ln(3/2)}\right\rfloor
```

positions such that **every** fiber has mass at most one including the empty word. Their only subset summing to zero is empty, and every nonzero fiber has mass at most $7/10+O(e^{-m/2000})$. For comparison, total weight gives the upper bound $m\le\ln p/\ln(3/2)$ for any selection under this cap.

Take a prime $q$ with $5(3/2)^m\le q\le10(3/2)^m$ by Bertrand's postulate applied to the floor of the lower endpoint. Thus $q\asymp p/\ln p$ and $mq<p$ for all sufficiently large $p$, by the explicit constant six. Write $I=[1,q]$ for an interval of positive representatives modulo $p$. Sample a power conditionally on its representative lying in $I$, then read this integer modulo $q$. Its resulting distribution has maximum nontrivial Fourier coefficient

```math
                  O\!\left(\frac p q\,p^{-\eta}\ln p\right)=o(1/m).     \tag{5}
```

Indeed on $\mathbb F_p$ extend the function $e^{2\pi i k t/q}$ on $1\le t\le q$ by zero, for $1\le k<q$. Its constant Fourier coefficient is zero. Its normalized Fourier coefficients have total absolute value $O(\ln p)$ uniformly in $k$. For frequency $j$ the modulus is bounded by $`p^{-1}\min(q,1/(2\|k/q-j/p\|))`$ from the geometric sum, with $`\|\cdot\|`$ denoting distance to the nearest integer. Summing over the equally spaced values of $j/p$ gives the bound. The interval indicator has the same bound and constant coefficient $q/p$. Bourgain's estimate for the original progression therefore bounds the unconditional twisted expectation by $O(p^{-\eta}\ln p)$ and the probability of the conditioning event by $q/p+O(p^{-\eta}\ln p)$. Division gives (5).

Apply (1) at modulus $q$ to $m$ independently sampled conditional powers. Some selection of distinct positions has maximum nonempty fiber at most $1/2+(3/2)^m/q+O(e^{-m/2000})\le7/10+O(e^{-m/2000})$. All its nonempty integer subset sums lie in $[1,mq]$ before either reduction. Since $mq<p$, equal original residues have equal integer sums and hence equal residues modulo $q$. Each nonzero original fiber inherits the bound from one auxiliary fiber, and zero contains only the empty subset. This proves the strong cap directly in the original cyclic group. The hypothesis here permits a polynomial-length interval of powers. Obtaining a fixed positive fraction on the prescribed short prefix of length $\lfloor\log_2\lceil\log_2p\rceil\rfloor$ remains open. [Integer packing and transfer to small expanding radices](packing-weighted-subset-sums-at-the-counting-limit-for-small-radices.md)
