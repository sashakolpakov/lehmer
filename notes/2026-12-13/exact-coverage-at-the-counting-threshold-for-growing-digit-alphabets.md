# Exact coverage at the counting threshold for growing digit alphabets

Let $n=\lceil\log_2p\rceil$. Write $A_{m,b}(z)$ for the residues of the polynomials in $z$ on the first $m$ sites with coefficients in $[0,b]\cap\mathbb Z$. Let $L_b(z)$ be the smallest $m$ such that $A_{m,b}(z)=\mathbb F_p$. Counting words gives $L_b(z)\ge\lceil\ln p/\ln(b+1)\rceil$.

Fix any nontorsion algebraic unit $\alpha$. Let $s=\lim_{j\to\infty}j^{-1}\ln|A_{j,1}(\alpha)|$ in characteristic zero. Prescribe any integer $b_0(n)\to\infty$ with $\ln b_0=o(n)$ and a constant $A\ge1$. There is a set of primes of positive density on which, at each prime, a single $x$ satisfies

```math
 \mathop{\mathrm{ord}}_p(x)>\sqrt p/(\ln p)^2,\qquad
 \ln |A_{n,1}(x)|=ns+o(n),\qquad
 L_b(x)=(1+o(1))\frac{\ln p}{\ln(b+1)}
 \quad (b\ge b_0,\ \ln b=o(n)).                                      \tag{1}
```

The same coverage holds simultaneously at $x^a$ for every $1\le a\le n^A$ coprime to a specified prime $q=q(n)=o(n)$. Here $x^q$ is a scalar reduction of $\alpha$. Uniformity in $b$ means the assertion holds along every sequence of caps in the stated range on the same primes and marks. At each cap there is a constructed width $(1+o(1))L_b(x^a)$ and a law on legal words at that width under which **every** residue has probability $(1+O(n^{-J}))/p$ for any prescribed constant $J>0$. This law uses four independent, shorter digit words. The distribution from uniformly sampling all legal words need not be the same.

Take $b_0=\lceil\ln n\rceil$. The finite-group formulation of Lehmer's conjecture remains equivalent if one assumes in addition that the growing digit alphabet first reaches the **entire field** at asymptotically the counting lower bound, even simultaneously for every $b\ge b_0$ with $\ln b=o(n)$. This assumption can accompany the previous requirements of an empty nonconstant annulus and digit injectivity below the counting threshold. Indeed the construction below uses exactly the same family of large-order radicals. Failure of Lehmer would give $s\le\ln M(\alpha)$ arbitrarily small. The forward direction follows from the published bound on ordinary binary sums under Lehmer. [Reduction with the annulus and the injective prefix](when-a-shrinking-annulus-contains-only-the-constant-character-at-a-slow-power-list.md#a-finite-group-equivalent-with-a-spectral-assumption) · [Breuillard and Varjú, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

## A finite additive construction covering every residue

Let $\nu$ be any law supported on $A_{m,D}(z)$. Define $K=p\sum_v\nu(v)^2$ and $f(h)=|\sum_v \nu(v)\exp(2\pi i hv/p)|^2$. Then
```math
     \sum_{u\ne0}\sum_{h\ne0} f(h)f(uh)=(K-1)^2.                         \tag{2}
```
This follows from Parseval and the bijection $u\mapsto uh$ at each $h\ne0$. For any $N$ distinct nonzero candidate multipliers there is one, say $u$, with inner sum at most $(K-1)^2/N$. Let $Z_1,\ldots,Z_4$ have law $\nu$ independently. Fourier inversion shows that the law of $Z_1-Z_2+u(Z_3-Z_4)$ differs at **each residue** from $1/p$ by at most $(K-1)^2/(Np)$.

If $u=\sum_{t\in T} z^t$ with $|T|=l$ and $T\subset[0,r)$, each output is a signed word of width at most $m+r$ and coefficient moduli at most $(l+1)D$. Adding the fixed word with every coefficient $(l+1)D$ uses digits $0,\ldots,2(l+1)D$. Thus the wider word covers the field once $N>(K-1)^2$. Taking $u$ instead from the integers $1,\ldots,N<p$ uses width $m$ and digit cap $2(N+1)D$. Repetition of a site when products are expanded is accounted for in the digit cap.

## Many near-uniform digit words before adding the short multiplier

Use dyads $X=2^{n-1}<p<2X$, and set $P$ equal to the minimal polynomial of $\alpha$, $d=\deg P$, $H=\ln M(P)$. Choose $q$ as in the annulus construction with its parameter $\lambda\to\infty$ sufficiently slowly that $\ln\lambda=o(\ln b_0)$. We may take one of its dyadically specified primes, or keep the full family of at most $n$ candidates there. Then $q\asymp n/\ln\lambda$, $q\gg n/\ln b_0$ with ratio tending to infinity, $q=n^{1-o(1)}$, and $P(T^q)$ is irreducible. Let $\beta^q=\alpha$. For $q\nmid a$ the elements $1,\beta^a,\ldots,\beta^{a(q-1)}$ are linearly independent over $\mathbb Q(\alpha)$. The annulus construction gives the order and binary rate in (1) and permits deletion of any further density-zero set of dyadic primes. [Irreducibility, prime selection and binary growth](when-a-shrinking-annulus-contains-only-the-constant-character-at-a-slow-power-list.md#choosing-all-the-radicals-on-the-same-primes)

For each $1\le m\le q$ set $D_m=\lceil(2X)^{1/m}\rceil$. Draw a uniform word on the first $m$ sites with digits $0,\ldots,D_m$. At $\beta^a$ its collision probability is $(D_m+1)^{-m}\le1/(2X)$. For the difference $W$ of two such words with nonzero native value,
```math
     \ln |N_{\mathbb Q(\beta)/\mathbb Q}(W(\beta^a))|
              \le dq\ln(1+mD_m)+amH .                                    \tag{3}
```
Each dyadic prime at which this value vanishes at some scalar root of $P(T^q)$ divides the norm. For fixed $q,a,m$, the sum over all dyadic primes of the maximum extra collision probability over scalar roots is thus at most the right side of (3) divided by $\ln X$, by averaging over the words. This is polynomial in $n$, since $\ln D_m\le n$ and $a\le n^A$. The number of tested triples is also polynomial in $n$. Therefore for some constant $C=C(A,d,H)$, all but $o(X/\ln X)$ dyadic primes give simultaneously $K\le n^C$ for these laws at every marked $z=x^a$. For example, after increasing $n$ to absorb fixed factors one can take $C=2A+9$. Only one alphabet per width is sieved, which allows all final digit caps to be handled together.

## Achieving the counting bound for each cap

Put $r=\lceil n^{1/3}\rceil$ and fix an integer $l>3(2C+J+2)$. Off polynomially many additional primes in $n$, all the $l$-term sums on distinct positions in $[0,r)$ at $z=x^a$ are distinct and nonzero, simultaneously for every eligible $q,a$. They are distinct and nonzero natively since $r<q$. Each unwanted coincidence or zero costs at most polynomially many primes by (3) with coefficient sum at most $2l$ and degree below $ar$. The number of such tests is polynomial for fixed $l$. We now have $\binom rl\ge n^{2C+J}$ candidate multipliers in (2).

For $b_0\le b\le\exp((\ln n)^2)$ put $U=\lfloor b/(2(l+1))\rfloor$. Eventually $U\ge2$. Take $m=\lceil\ln(2X)/\ln U\rceil$. Then $D_m\le U$, $m\le q$, and (2) makes $A_{m+r,b}(z)$ cover the field with the claimed pointwise probability. The changes from $\ln(b+1)$ to $\ln U$ and from $\ln p$ to $\ln(2X)$ cost a vanishing relative fraction of the counting width uniformly, and $r=o(m)$ throughout this range.

For $b>\exp((\ln n)^2)$ instead take the integers $1,\ldots,N$ for $N=\lceil n^{2C+J+1}\rceil$. They are distinct modulo $p$. Use $U=\lfloor b/[2(N+1)]\rfloor$ and again $m=\lceil\ln(2X)/\ln U\rceil$. Now $\ln U=\ln b-O_{C,J}(\ln n)$ and width $m$ suffices. The ceiling costs a vanishing relative fraction whenever $\ln b=o(n)$. Both cases prove (1). A single exceptional set can be fixed for any prescribed $J$; the coverage conclusion already follows with $J=1$.

## The complete representation counts at the first covering width

On the same marks, for each $b$ in (1) with $\ln b=o(n)$, the digit map remains injective through $(1-o(1))\ln p/\ln(b+1)$ sites. More precisely **all** words remain distinct through
```math
               m_- = \left\lfloor\frac{\ln X-\sqrt n}{\ln(2b+1)}\right\rfloor .
```
For each width $m_-$ test the largest integral coefficient cap allowed by the displayed inequality $m_-\ln(2b+1)\le\ln X-\sqrt n$. There are at most $X\exp(-\sqrt n)$ difference words at that width. Their nonzero native values have polynomial logarithmic norm by (3), and there are polynomially many widths, strides and radical indices. The density-zero exclusion works for all caps together. Only widths below $q$ need testing; this includes the asserted $m_-$.

At the first covering width $L_b$ every residue has between one and $(b+1)^{L_b-m_-}=p^{o(1)}$ representations by actual digit words. Indeed, after conditioning on the suffix there is at most one prefix for a prescribed residue. The reciprocal lower bound from a covering, and the injective prefix upper bound, give $p^{-1-o(1)}\le\Pr(Z=v)\le p^{-1+o(1)}$ for the walk with genuinely uniform independent digits at that time. The stronger $1+O(n^{-J})$ relative error above is for the four-word construction at its stated width.

## Independent uniform digits at larger caps

There is a finite comparison requiring just exact coverage at a smaller alphabet. Suppose $A_{M,c}(z)=\mathbb F_p$ and $b\ge c$. Let $U_b$ be the endpoint of $M$ independent uniform digits in $[0,b]$. For every residue $v$,
```math
        (1-c/(b+1))^M\le p\Pr(U_b=v)\le(1+c/(b+1))^M .
```
Select one legal $c$-digit representative per residue and choose a representative uniformly, obtaining a random vector $W$ with uniform endpoint. Adding independent uniform digits from $[0,b-c]^M$ keeps the endpoint uniform. Its word law is supported inside $[0,b]^M$ and each word has mass at most $(b-c+1)^{-M}$, which bounds the number of $b$-words at each endpoint below. For the upper bound add a vector uniform on $[0,b+c]^M$ to $W-c\mathbf 1$. Every $b$-word has probability exactly $(b+c+1)^{-M}$ in the resulting distribution, whose endpoint is again uniform.

Thus when $\ln b/\ln n\to\infty$ and $\ln b=o(n)$ the genuine independent digit law has pointwise probabilities $(1+O(n^{-J}))/p$ at a constructed width $(1+o(1))L_b$. Apply the coverage proof with $c=\lfloor b/n^{J+2}\rfloor$; its log is asymptotic to $\ln b$. The required width remains below $q$ since the proof needs $\ln c\gg n/q$, which follows from $\ln c\sim\ln b\ge\ln b_0$ and $n/q=o(\ln b_0)$. The comparison then has $Mc/(b+1)=O(n^{-J-1})$.

There are also caps where this independent-law conclusion holds at the exact minimum. From the integer-multiplier construction, at every $m\le q$ the cap $c_m=2(1+\lceil n^{2C+2}\rceil)\lceil (2X)^{1/m}\rceil$ covers the whole field. If $b\ge n^{J+1}c_m$ but $(b+1)^{m-1}<p$, the first covering width is exactly $m$ and $mc_m/(b+1)\le n^{-J}$. For $2\le m=o(\sqrt{n/\ln n})$, the counting interval in $\ln(b+1)$ has length $\ln p/[m(m-1)]\gg\ln n$, whereas the required margin at its lower end is only $O_{C,J}(\ln n)$. This describes the covered portion of each such interval.
