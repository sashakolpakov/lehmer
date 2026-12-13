# Counting one binary collision through successive squarings

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$ and $x$ an element of $\mathbb F_p^\times$ of order greater than $2n^2$. Draw two independent uniformly random subsets of $`\{0,\ldots,n-1\}`$ and let $G$ be the difference of their generating polynomials. For $k\ge1$ write

```math
 r_{p,k}(x)=\Pr\big[G(x^{2^j})=0\ \text{and}\ G(-x^{2^j})\ne0
                      \text{ for every }0\le j\lt k\big].
```

At a positive reading the two subset sums agree. At the corresponding negative reading, evaluating at the negative multiplier reverses the contributions of the odd positions. The second test therefore says that the even-position sums of the two words differ. The same two subsets are used throughout.

**A finite criterion.** Lehmer's conjecture holds if and only if there is a fixed $k$ such that, outside a set of primes of relative density zero, every eligible $x$ has $r_{p,k}(x)\le p^{-1/4}$. Under a uniform Mahler gap the number of exceptional primes in $[X,2X]$ is $O_k(X^{1/2}\log^2(2X))$ for a suitable fixed $k$.

**An unconditional bound.** Write $N=\lceil\log_2(2X)\rceil$. One can take

```math
       k=\left\lceil3\log_2\!\left(\frac{\ln N}{\ln\ln N}\right)\right\rceil+C
```

for all sufficiently large $X$, with an absolute constant $C$. Then every eligible $x$ satisfies the same bound outside $O(X^{1/4}(\ln X)^5)$ primes in $[X,2X]$. Establishing such a bound for one fixed $k$ is open. This is a count of pairs at the full binary width. The published finite-field criterion uses a uniform estimate on the number of distinct subset sums, or coverage by a repeated sumset. [Breuillard and Varjú, Theorems 3 and 4](https://arxiv.org/pdf/1810.13363#page=2)

## An exact cyclic-group count

Put $x_j=x^{2^j}$, $y_j=x_j^2$ and $A=\mathrm{diag}(x_0,\ldots,x_{k-1})$. For each length $m$, let $\nu_m$ be the joint law of $(H(y_j))_{j<k}$ for the signed difference $H$ of two independent fair binary words of length $m$. Splitting even and odd positions in $G$ gives the exact formula

```math
 r_{p,k}(x)=\sum_{z\in(\mathbb F_p^\times)^k}
     \nu_{\lfloor n/2\rfloor}(z)\,
     \nu_{\lceil n/2\rceil}(Az).
```

Indeed the two vectors $E,O$ from the even and odd positions are independent. Equality at the positive points says $E=-AO$. At a negative point the difference then equals $-2x_j O_j$, so every coordinate of $O$ must be nonzero. The even difference law is symmetric. When $n$ is even, this is the weighted count of adjacent pairs under $z\mapsto Az$ on the multiplicative torus. The cycles have length $`\mathop{\mathrm{ord}}_p x`$, since their first coordinate is nonzero. The open estimate concerns the distribution of the subset sums on those cycles.

## From the pair count to ordinary subset sums

Let $S_n(x)$ denote the distinct subset sums at the original multiplier. Suppose one signed binary difference $B$ of width $L$ passes all $k$ tests, $n\ge L+k$, and each $-x_j$ has multiplicative order greater than $k$. Then

```math
             |S_n(x)|^{2^k-1}\, r_{p,k}(x)\ge 4^{-(L+k)}.
```

To see this, reserve the last $L+k$ positions and start with any pair in the first $m=n-L-k$ positions that agrees at every positive reading. In the reserved positions append one fixed word pair encoding $T^\ell B$ for a choice $0\le\ell\le k$. All positive agreements persist. At each negative point the added difference is $(-x_j)^{m+\ell} B(-x_j)$. Its $k+1$ possible values are distinct, so that coordinate forbids at most one shift. At least one shift passes all $k$ tests. The probability of its prescribed digits in the reserved block is $4^{-(L+k)}$.

If $q_t$ is the probability of positive agreements alone at width $t$, then $q_m\ge q_n$, since convolution by an independent probability distribution contracts the squared $\ell^2$ norm of the joint word law. Moreover $q_n\ge1/\prod_{j<k}|S_n(x_j)|$. Every word at $x_j$ is a word supported on every $`2^j`$th position in a word of length $2^j n$ at $x$. Splitting that word into $2^j$ consecutive blocks gives $|S_n(x_j)|\le |S_n(x)|^{2^j}$. Multiplication proves the claim.

In particular the unconditional depth above, at its nonexceptional primes, gives $|S_n(x)|\ge p^{1/(8(2^k-1))}$ wherever one witness has $L+k\le(\log_2 p)/16$. The required negative orders hold for large $p$ since $\mathop{\mathrm{ord}}(-x_j)\ge\mathop{\mathrm{ord}}(x)/2^{j+1}$. At any fixed algebraic nontorsion multiplier admitting one witness of fixed width, the same argument shows that requiring all negative disagreements costs a bounded factor in the positive collision probability at every subsequent width.

## Counting the primes where word relations fail to lift

Use natural logarithms below. Temporarily fix a width $n$ occurring on the dyad. For signed differences $G,H$ define $E_p(G,H)$ to mean that for some nonmonomial monic irreducible rational factor $P$ of the nonzero polynomial $G$ and some $0\le j<k$, the integer $`\mathop{\mathrm{Res}}(P,H(T^{2^j}))`$ is nonzero and divisible by $p$. Put $E_p(0,H)=0$. Removing an initial power of $T$ and normalizing the leading sign of $G$ gives a monic unit polynomial. All the indicated factors therefore have constant term $\pm1$.

For $a=2^j$ a nonzero resultant has size at most $n^{\deg P}M(P)^{a(n-1)}$, by evaluating $H$ on the powers of the conjugates. The product of the measures of the distinct factors of $G$ is at most $M(G)\le\sqrt n$ by Jensen and Parseval. The sum of their degrees is at most $n-1$. Summing logs over just the nonzero resultants gives

```math
 \#\{p\in[X,2X]:E_p(G,H)\}
 \le \frac{n\ln n}{\ln X}\big(k+(2^k-1)/2\big).
```

This deterministic estimate holds also for $H=G$. For independent differences $G,H$ write $s_p=\Pr E_p(G,G)$ and $c_p=\Pr E_p(G,H)$. Taking expectations and allowing for the at most two widths on the dyad gives

```math
         \sum_{X\le p\le 2X}(s_p+c_p)\ll 2^k\ln(2N).                 \tag{1}
```

Averaging before counting primes avoids paying for the number of possible words.

## What one observed pair forces

Say $G$ succeeds if it passes the stated tests at $x$. Write $r=r_{p,k}(x)$. Suppose $G$ succeeds and $E_p(G,G)$ fails. Since $G(x)=0$, at least one of its irreducible factors $P$ vanishes at $x$ modulo $p$. Let $\alpha$ be a root. Every $G(\alpha^{2^j})$ vanishes, since the corresponding resultant vanishes modulo $p$ and cannot be a nonzero multiple of $p$. Every $G(-\alpha^{2^j})$ is nonzero, since the map $\mathbb Z[\alpha]\to\mathbb F_p$ sending $\alpha$ to $x$ sends it to a nonzero residue. Also $\alpha$ is nontorsion. A cyclotomic factor of degree at most $n$ has conductor at most $2n^2$ by $\varphi(v)\ge\sqrt{v/2}$, whereas the order of its reduction divides its conductor.

Set $\beta_j=\alpha^{2^j}$. If the degree dropped from $\beta_j$ to $\beta_j^2$, the two roots $\pm\beta_j$ of the relative quadratic would be conjugate, contradicting the two evaluations of $G$. Thus the power fields agree through $j=k$. For $h=\ln M(\alpha)>0$, the minimal polynomial $P_j$ of $\beta_j$ has log measure $2^j h$. These are distinct for $0\le j<k$. Their product $D$ divides $G$ and satisfies

```math
                  \ln M(D)=(2^k-1)h,\qquad k\deg P\le n-1.             \tag{2}
```

If another word difference $H$ succeeds and $E_p(G,H)$ fails, the same resultant argument forces $D\mid H$. For a monic integral unit polynomial of log measure $t>0$ every binary-word atom modulo that polynomial has probability at most $e^{-nI(t)}$, where

```math
       I(t)=v\mathop{\mathrm{arctanh}}v-t,\qquad v=\sqrt{1-e^{-2t}}.
```

The bound applies to reducible polynomials. Conditioning on one of the two words gives the same upper bound on the probability of a collision. The function $I$ increases from zero to $\ln2$. [Binary fiber bound and its proof](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Let $h_0$ be a lower bound for the positive log measure of algebraic units of degree at most $\lfloor(n-1)/k\rfloor$ and put $u=\exp(-nI((2^k-1)h_0))$. When this degree bound is zero no successful $G$ can escape $E_p(G,G)$, and we may put $u=0$. Integrating over the first successful $G$ for which $E_p(G,G)$ fails gives

```math
                    c_p\ \ge\ (r-s_p)_+(r-u)_+.                        \tag{3}
```

The bound (1) controls the same $s_p,c_p$ simultaneously for every $x$.

## The two upper bounds

Choose $k$ so that $(2^k-1)h_0\ge\ln2$. Then $I(\ln2)\ge(1-e^{-2\ln2})/2=3/8>(\ln2)/4$, since $I'(t)\ge e^{-2t}$. Thus $u\le p^{-1/4}/2$ throughout a sufficiently large dyad. If any eligible mark has $r>p^{-1/4}$, (3) gives either $s_p>p^{-1/4}/2$ or $c_p>p^{-1/2}/4$. By (1) the number of such primes is

```math
                         O\big(X^{1/2}2^k\ln(2N)\big).                  \tag{4}
```

Under Lehmer's conjecture $h_0$ is an absolute positive constant. Unconditionally Dobrowolski's theorem gives $h_0\ge c(\ln\ln N/\ln N)^3$ uniformly over degrees at most $N$, for sufficiently large $N$, after decreasing $c$ to cover bounded degrees. This proves both estimates. [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

At the displayed unconditional depth one can improve (4) to $O(X^{1/4}2^k\ln(2N))$. Indeed $2^k/\ln N\to\infty$, so (2) and $M(G)\le\sqrt n$ force $M(P)\le2$. Every possible $P$ has degree at most $N/k$. The number of monic unit polynomials of degree at most $N/k$ with measure at most two is $\exp(O(N/k))$, by summing the fixed-degree bound of Dubickas and Konyagin. For each eligible candidate with stable power fields, the corresponding product $D$ is determined over $\mathbb Q$. The probability that a random difference belongs to its ideal is at most $\exp(-3n/8)$ by the same choice of $k$. A union bound over the candidates gives $r\le s_p+\exp(-3n/8+O(N/k))$. The second term is $o(p^{-1/4})$ as $k\to\infty$. Applying (1) to $s_p$ alone proves the improvement. [Dubickas and Konyagin, equation (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4)

## Split reductions in the absence of a gap

Fix $k$ and any $\eta>0$. If there is no gap, choose a nontorsion unit $\alpha$ of least degree below an arbitrarily small positive log-measure cutoff. Put $h=\ln M(\alpha)$. All its positive powers generate its field. Indeed if $[\mathbb Q(\alpha):\mathbb Q(\alpha^a)]=e>1$, the norm $b$ of $\alpha$ to that subfield satisfies $b^a=(\alpha^a)^e$. Hence $b$ is a nontorsion unit of smaller degree, and $\ln M(b)\le h$ by the height formula. Under gap failure such units suffice since a nonunit algebraic integer, or an irreducible nonmonic primitive polynomial of positive measure, has measure at least two.

For each $j<k$ the two numbers $\beta_j=\alpha^{2^j}$ and $-\beta_j$ have distinct minimal polynomials. Otherwise an embedding carrying one to the other would fix its square, which generates the same field. Points at different levels have distinct log measures. Consequently adjoining the minimal polynomial of any negative point to the product $D$ in (2) increases the log measure by at least $h$.

Put $s=(2^k-1)h$. For fixed $\alpha,k$, the number of joint positive endpoints of a binary word of width $n$ is at most $\exp(ns+O_{\alpha,k}(\ln(2n)))$. At each $\beta_j$ count points in the archimedean embedding lattice of $\mathbb Z[\beta_j]$. At an embedding $\sigma$ the coordinate lies in a disk or interval of radius $n\max(1,|\sigma\beta_j|)^{n-1}$. A bounded fundamental cell gives the stated bound after multiplying over $j$, counting complex places twice. Cauchy–Schwarz gives a positive collision probability at least the reciprocal of this bound. Of these collisions the probability of also agreeing at any negative point is at most $k\exp[-nI(s+h)]$ by the atom bound. Since $I(t)\ge(1-e^{-2t})/2\ge t-t^2$, choosing $0<h\le1/(2\cdot4^k)$ gives $I(s+h)\ge s+h/2$. Hence the probability of passing all tests over the number field is at least $\exp(-ns-O_{\alpha,k}(\ln(2n)))$ for large $n$.

Choose $h$ also small enough that $s<\eta\ln2$ and $2^{k-1}h<\ln2$. At primes splitting completely in a fixed normal closure, reduce $\alpha$ to $x$. All equalities and inequalities transfer for every pair of words simultaneously for sufficiently large $p$. A nonzero value $G(\pm\alpha^{2^j})$ has absolute norm at most $n^{\deg\alpha}\exp((n-1)2^j h)<p$. The number of split primes on $[X,2X]$ is asymptotic to a positive constant times $X/\ln X$. The primes where a reduction has order at most $2N^2$ divide the nonzero integer product of the norms of $\alpha^i-1$ for $1\le i\le 2N^2$. Its log absolute value is $O_\alpha(N^4)$, so removing those primes preserves the positive proportion. Every remaining prime has an eligible mark with $r_{p,k}(x)>p^{-\eta}$ for all sufficiently large $X$. Taking $\eta=1/4$ proves the converse. [Chebotarev density theorem](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf#page=3)

The converse also holds when the two subsets must have equal sizes. More generally one can require equality of their sums of $\binom{i}{j}$ over the selected positions for every $0\le j<L$, with $L=o(\sqrt{n/\ln n})$. The number of additional joint values is at most $\prod_{j=1}^{L}(1+\binom{n}{j})=\exp(o(n))$. Enforcing these agreements in the Cauchy–Schwarz lower bound leaves the strict exponential separation from the negative collisions intact.
