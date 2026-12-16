# Products of ordinary binary sums at the square-root width

Let $p$ be an odd prime. For $x\in\mathbb F_p^\times$, let $S_m(x)$ consist of the sums of subsets of $1,x,\ldots,x^{m-1}$, including zero. Write $S_m(x)^{(k)}$ for its set of $k$-fold products, with repetitions allowed. Put $s=\lceil(\log_2p)/2\rceil$.

At **every prime**, for every $W\ge1$, all but at most $(p-1)/W$ multipliers satisfy, simultaneously for every $m\ge s$,
~~~math
                   |S_m(x)^{(2)}|\ge\frac{p-1}{10sW}.                 \tag{1}
~~~
This covers every width at which $|S_m(x)|\ge\sqrt p$, since $|S_m(x)|\le2^m$. With $W\to\infty$ and $\log W=o(\log p)$, the products occupy $p^{1-o(1)}$ residues at a proportion tending to one of the multipliers. The same lower bound holds for the reciprocal collision probability of two independent fair words multiplied at width $s$. No hypothesis on the order or on the growth of a short prefix is needed.

There is a quantitative distinction between an exponent tending to one and a proportion tending to one. At the eligible multiplier $2$, every prime admits widths with $|S_m(2)|\asymp\sqrt p(\log p)^{0.04}$ at which the products occupy $o(p)$ residues. At that same multiplier $\sqrt p\log p$ times any diverging factor suffices for a proportion tending to one. The last section proves both statements.

## A root count for two factors

At width $s$, take four independent uniform binary polynomials $F_1,\ldots,F_4$ of degree below $s$, including the zero word. Let $C_{s,2}(x)$ be the probability that $F_1(x)F_2(x)=F_3(x)F_4(x)$. Each coefficient of $G=F_1F_2-F_3F_4$ has absolute value at most $s<p$. If $G$ is nonzero over the integers it stays nonzero modulo $p$, and has at most $2(s-1)$ roots. For the identity $G=0$ to hold it must also hold at $2$, where the four values are independent uniform integers in $[0,N-1]$ for $N=2^s$.

Among the integer quadruples with $ab=cd$, at most $(2N-1)^2$ have zero product. For positive products write $a=gu$, $c=gv$ with $(u,v)=1$, so $b=hv$ and $d=hu$. For $j=\max(u,v)$ there are at most $2j$ choices of the pair, and at most $(N/j)^2$ choices of $(g,h)$. Thus the probability of the polynomial identity is bounded by $(6+2\ln N)/N^2$. Averaging over nonzero multipliers gives
~~~math
  \frac{1}{p-1}\sum_{x\ne0} C_{s,2}(x)
       \le \frac{6+2s\ln2}{4^s}+\frac{2(s-1)}{p-1}
       \le \frac{10s}{p-1}.                                          \tag{2}
~~~
The last step uses $4^s\ge p$. Markov's inequality and Cauchy–Schwarz give (1), first at $s$ and then at every larger width by inclusion of supports. More generally the first inequality of (2) holds at every $1\le s<p$, including widths below the square-root threshold.

## Several factors and widths below the threshold

For integers $k,s\ge1$ with $s^{k-1}<p$, draw $k$ independent binary words uniformly among the $2^s-1$ words other than the zero polynomial. Allow all their evaluations, including zero in the prime field. Let $C^+_{s,k}(x)$ be the probability that two independent draws of the resulting product agree. Then
~~~math
  \frac{1}{p-1}\sum_{x\ne0} C^+_{s,k}(x)
    \le 24^k s^{(k-1)^2}2^{-ks}+\frac{k(s-1)}{p-1}.                   \tag{3}
~~~
Indeed a coefficient of a product is at most $s^{k-1}$, by prescribing the first $k-1$ exponents in a term. The difference between two products therefore either is an integral identity or has at most $k(s-1)$ roots modulo $p$.

An integral identity gives an identity of monic nonzero polynomials over $\mathbb F_2$. Each binary word has its own reduction. Any identity $\prod_i f_i=\prod_j g_j$ in that ring admits a $k\times k$ matrix of monic factors $h_{ij}$ with row products $f_i$ and column products $g_j$. For each irreducible factor, allocate its copies to cells using its multiplicities in the rows and columns as the margins. The totals agree, so this can be done greedily. Each resulting matrix determines its tuple.

Write $d_{ij}=\deg h_{ij}$. For prescribed row and column degrees below $s$, the upper left $(k-1)\times(k-1)$ entries determine the degree matrix, giving at most $s^{(k-1)^2}$ possibilities. If the total degree is $k(s-1)-u$, the deficits of the row sums from $s-1$ sum to $u$, and so do those of the columns. The number of margin pairs is at most $\binom{u+k-1}{k-1}^2$. Each degree matrix then allows $2^{k(s-1)-u}$ choices of its monic entries. Finally
~~~math
 \sum_{u\ge0}2^{-u}\binom{u+k-1}{k-1}^2
 \le\left(\sum_{u\ge0}2^{-u/2}\binom{u+k-1}{k-1}\right)^2
 =(1-2^{-1/2})^{-2k}.
~~~
Divide by $(2^s-1)^{2k}$ and use $2(1-2^{-1/2})^{-2}<24$. This proves the first term in (3).

Let $B_{s,k}$ be the right side of (3). For every $W\ge1$, at least a fraction $1-1/W$ of the multipliers satisfy $|S_s(x)^{(k)}|\ge 1/(WB_{s,k})$. For each fixed $k$, a **single set** of proportion $1-o(1)$ of the multipliers at each prime satisfies (4) along every sequence of widths $s\to\infty$.
~~~math
                   \ln |S_s(x)^{(k)}|
                    =(1+o(1))\min(ks\ln2,\ln p).                     \tag{4}
~~~
To see the simultaneous assertion, put $b=\lfloor(\log_2p)/(4k)\rfloor$ and $c=\lceil(\log_2p)/k\rceil$. There are at most $2^{2kb}$ pairs of word-product tuples at width $b$. Outside a fraction $O_k(b2^{2kb}/p)=o(1)$, no nonidentical pair of product polynomials coincides upon evaluation. Padding shorter words with zeros gives the same injectivity at every smaller width. The first term of (3) alone therefore bounds the collision probability throughout $s\le b$ there. Its logarithmic loss is $O_k(\ln(2s))$. For $b<s\le c$, use (3) with $W=(\ln p)^2$ and discard the union of the exceptional sets, of proportion $O_k(1/\ln p)$. This proves (4) with additive error $O_k(\ln\ln p)$ in this range. Every $s>c$ inherits the support bound at $c$ by inclusion. The matching upper bound is $\min(2^{ks},p)$ at all widths.

At a prescribed critical scale $ks\ln 2\sim\ln p$, (3) also gives $p^{1-o(1)}$ distinct products for a proportion tending to one if $k$ grows with $k^2\ln(2s)=o(\ln p)$. For these parameters $s^{k-1}<p$ holds eventually, and $W=\ln p$ suffices.

## The multiplication table at the eligible multiplier two

Since $p\mid2^{\operatorname{ord}_p(2)}-1$, the order of $2$ is at least $\lceil\log_2p\rceil$. For $N=2^m\le p$, its endpoints are exactly $[0,N-1]$. Let $A(N)$ count the distinct positive integer products of two positive integers at most $N$. Ford's multiplication-table theorem gives
~~~math
  A(N)\asymp \frac{N^2}{(\ln N)^\delta(\ln\ln N)^{3/2}},\qquad
      \delta=1-\frac{1+\ln\ln2}{\ln2}=0.08607\ldots .
~~~
Reduction gives $|S_m(2)^{(2)}|\le1+A(N)$. Thus for $N\asymp\sqrt p L$, with $1\le L=p^{o(1)}$, the product density tends to zero whenever $L=o((\ln p)^{\delta/2}(\ln\ln p)^{3/4})$. The power $N$ can be chosen within a factor two of any prescribed target in this range. Conversely, as soon as $N\ge\sqrt p$, the products of factors through $\lfloor\sqrt p\rfloor$ inject under reduction (the factors are available because $p$ is nonsquare). This yields the unconditional lower bound $\gg p/((\ln p)^\delta(\ln\ln p)^{3/2})$ in this example. [Ford, Corollary 3](https://arxiv.org/pdf/math/0401223#page=7)

Garaev and Karatsuba prove that the products of primes $q\le\sqrt p$ with positive integers $y\le\Delta\sqrt p\log p$ cover $(1+O(\Delta^{-1}))p$ residues for any $\Delta\to\infty$. Taking $N-1\ge\Delta\sqrt p\log p$ puts all these factors in $S_m(2)$, and gives an $O(\Delta^{-1})$ missing fraction at every prime. Scaling by $2^{1-m}$ gives the same support sizes at $x=2^{-1}$. [Garaev–Karatsuba, Corollary 1.2](https://doi.org/10.1017/S0013091505000969)

For every Hilbert cube of size $p^{1/2+o(1)}$, Shkredov's product bound gives at least $p^{11/18-o(1)}$ products. For larger arbitrary Hilbert cubes $H\subseteq\mathbb F_p$, Shparlinski's general bound for missing products is $\ll p^{19/8}|H|^{-3/2}$, which gives a proportion tending to one for $|H|/p^{11/12}\to\infty$. Uniform near-full support at exponent one for every eligible multiplier at the square-root threshold remains open here. [Shkredov, Theorem 19, equation (16)](https://arxiv.org/pdf/2008.00764#page=10) · [Shparlinski, Corollary 1.2](https://arxiv.org/pdf/2201.00585#page=3)
