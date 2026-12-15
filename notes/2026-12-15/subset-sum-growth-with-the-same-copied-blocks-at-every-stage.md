# Subset-sum growth with the same copied blocks at every stage

Let $p$ be prime and $x\in\mathbb F_p^\times$. Take an integer $N$ with $`\mathop{\mathrm{ord}}_p(x)\ge N`$ and $p>N^{2N}$. These hypotheses hold for the original width $N=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ at every sufficiently large eligible prime. All logarithms below are natural.

For large $N$, one can partition some of the first $N$ positions into at most $\exp(C\log N/\log\log N)$ disjoint nonempty sets. Require a binary word to be constant on each set and zero elsewhere. Its number $Y$ of distinct sums satisfies

~~~math
                 \log Y \ge c\,\frac{(\log N)^{9/4}}{(\log\log N)^{5/4}}.                 \tag{1}
~~~

The sets have a common prescribed structure. Their indicators are the coefficient vectors of **all** products $\prod_{j\in J}D_j(X)$ over subsets $J$ of a single list. Each $D_j$ has exactly $k$ terms, all with coefficient one, where $k\asymp(\log N/\log\log N)^{1/4}$. In an initial segment of the same construction, every one of the $2^b$ words on the $b$ sets has a distinct sum, with $b\gg (\log N)^{5/4}/(\log\log N)^{1/4}$. Constants are absolute. For unrestricted words at the original short width there are stronger arithmetic lower bounds. The target $\log Y_N(x)\gg N$ for the full word remains open. [Earlier incidence argument with one translated copy](../../research/lehmer-mahler-measure/triangular-growth-factors-for-geometric-subset-sums-in-a-prime-field.md) · [Unrestricted arithmetic bound](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md)

## How many multipliers can copy a block?

Suppose the current positions lie in $[0,m)$. For $1\le i\le k$ choose one exponent $e_i$ in the integer interval $[(2i-1)m,2im)$. Each possible $D(X)=\sum_i X^{e_i}$ places the $k$ copies of the entire block on disjoint intervals above the original one. All positions lie in $[0,(2k+1)m)$. Write $L$ for the number of distinct values $D(x)$. Whenever $(2k+1)m\le N$,

~~~math
                    \log L\ge k\log m-C_0 k^5\log(2k).                   \tag{2}
~~~

If all width-$`N`$ binary sums are distinct, $L=m^k$. Otherwise take a nonzero signed collision, trim powers of $X$, and choose its sign to make it monic. It has a monic irreducible factor $P$ with $P(x)=0\bmod p$. For a complex root $\alpha$ of $P$ the entire binary equality partition through width $N$ agrees at $\alpha$ and $x$. Indeed $M(P)\le\sqrt N$ by the coefficient norm of the signed collision. For any signed difference $F$ of width $N$ relatively prime to $P$, its resultant has absolute value at most $N^{\deg P}M(P)^N<p$. It cannot vanish modulo $p$. Distinct powers among the first $N$ at $x$ stay distinct at $\alpha$.

To bound collisions between two choices of $D(\alpha)$, partition their $2k$ labelled signed terms into minimal vanishing subsums. Each block has size $s\ge2$. Fixing one of its exponents costs at most $m$ choices. Divide by that term. The other $s-1$ powers belong to a multiplicative group of rank at most $s-1$ in $(\mathbb C^\times)^{s-1}$. For $u$ variables in a multiplicative subgroup of rank $v$, Amoroso and Viada bound the number of nondegenerate solutions of a linear equation with nonzero coefficients and right side one by $(8u)^{4u^4(u+v+1)}$. Here $u=s-1$ and $v\le s-1$, so there are at most $\exp(C s^5\log(2s))$ tuples of ratios. The same estimate for $s=2$ follows directly. Once the ratios are fixed there is at most one choice of every remaining exponent in its interval, even when $\alpha$ is torsion. There are at most $k$ blocks and at most $(2k)^{2k}$ partitions. Since $\sum s^5\log(2s)\le(2k)^5\log(4k)$, the number of pairs is at most $m^k\exp(C_0 k^5\log(2k))$. Cauchy–Schwarz on the $m^k$ choices gives (2). [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

## Choosing one multiplier for all words

Let $A$ be the distinct sums of the current words, interpreted at $\alpha$. From a list of $L$ distinct complex numbers $z$, at least one satisfies

~~~math
          |A+zA|\ge c_1 |A|\min(|A|,\sqrt L).                           \tag{3}
~~~

Indeed, if every projection has size at most $T$, the $L$ directions use at most $LT$ lines covering the points of $A\times A$ in each direction. Tóth bounds the incidences of $v$ points and $e$ distinct complex lines by $Cv^{2/3}e^{2/3}+3v+3e$. Writing $a=|A|$, this gives $La^2\ll (a^2LT)^{2/3}+a^2+LT$. For large $L$, this forces $T\gg\min(a\sqrt L,a^2)$. A bounded $L$ costs only a change of constant. If $L>|A-A|^2$, one can instead insist that $|A+zA|=a^2$ by excluding all quotients of differences with nonzero denominator. For $a\ge2$ this excludes $z=0$. [Tóth, Theorem 1](https://arxiv.org/pdf/math/0305283#page=1)

Use the slopes $z=D(\alpha)$ in (3). Every sum on the left comes from an ordinary binary word on $[0,(2k+1)m)$, so the same cardinality holds at $x$. If the entire width-$`N`$ partition is collision-free, every choice gives exactly $a^2$ directly. Keeping this one $D$ for the whole family replaces the previous list of disjoint sets by their original positions and their $D$-translated copies, with the $k$ copies of each one taken together. Starting with the single position zero gives exactly the indexed products in the statement.

## Iteration and the free initial choices

Start at $m_0=\lfloor\sqrt N\rfloor$, using only position zero. Put $m_{j+1}=(2k+1)m_j$ and stop before exceeding $N$. Choose

~~~math
             k=\left\lfloor c_2
                    (\log N/\log\log N)^{1/4}\right\rfloor
~~~

with $c_2>0$ a sufficiently small absolute constant. At each complete step (2) gives $\log L\ge k\log N/4$. There are $\asymp\log N/\log\log N$ complete steps in all.

When all binary sums on $b$ sets are distinct, $|A-A|\le3^b$. Thus whenever $b\log 9<k\log N/4$ the quotient exclusion allows another doubling with all words distinct. Starting at $b=1$ gives the claimed free initial segment in $O(\log\log N)$ steps. Its final $\log|A|$ is at least an absolute positive multiple of $k\log N$. At each remaining step (3) therefore increases $\log |A|$ by at least another absolute multiple of $k\log N$. Multiplying by the number of remaining steps gives (1). Each complete step doubles the number of sets, giving the asserted upper bound on the number of independent binary choices.
