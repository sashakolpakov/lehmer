# Which quantum modular congruences survive a first Graeffe drop?

Let $P$ range over minimal polynomials of nontorsion algebraic units, let $P^{[m]}$ raise its roots to their $m$th powers with multiplicities, and put

~~~math
 G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1,\qquad
 a_m=m^{-1}\ln G_m,\qquad h=\inf_P\ln M(P).
~~~

Here $\|\cdot\|_1$ sums the absolute values of the coefficients. At log-measure threshold $\lambda$ retain the widths with $a_m\ge\lambda$. The following test applies to any threshold and any later pattern of retained widths. It uses the dissection of the Kontsevich–Zagier series, whose normalized root-of-unity values satisfy a weight-$3/2$ quantum modular law. [Zagier, Example 3](https://people.mpim-bonn.mpg.de/zagier/files/qmf/fulltext.pdf#page=10)

## The first omitted width determines a polynomial on the forbidden classes

Fix a prime $\ell>3$ and a set $S$ of retained widths. In $\mathbb F_\ell[q]/(q^\ell-1)$ form

~~~math
 E_m(q)=\prod_{i=1}^m(1-q^i),\qquad
 Z_S(q)=1+\sum_{\substack{1\le m<\ell\\m\in S}}E_m(q)
       =\sum_{j=0}^{\ell-1}z_jq^j .
~~~

Let $B_\ell$ consist of the $(\ell-1)/2$ indices $j$ for which $24j+1$ is a quadratic nonresidue. The full sum has $z_j=0$ on $B_\ell$, even when coefficients are folded modulo $q^\ell-1$ over the integers. Indeed Ahlgren and Kim's Theorem 1 with $t=\ell$ and $N=\ell-1$ says that the dissection polynomial in every nonpentagonal class is divisible by $1-q$. Its value at one is exactly the folded coefficient. The pentagonal classes are precisely the $j$ for which $24j+1$ is a square, including zero, by the Chinese remainder theorem. [Ahlgren and Kim, Theorem 1](https://arxiv.org/pdf/1408.1334#page=2)

If $M<\ell$ is the first omitted width, there is a polynomial $D\in\mathbb F_\ell[X]$ of **exact degree** $R=\ell-1-M$ such that

~~~math
 z_j=-D(j)\quad(j\in B_\ell),\qquad
 [X^R]D=M!/R! .
~~~

In particular at most $\ell-1-M$ of the classical zeros can survive. At the least prime strictly above $M$, their surviving fraction tends to zero as $M\to\infty$, by the prime number theorem.

To prove the formula, write the full sum minus $Z_S$ as $\sum_{k=M}^{\ell-1}c_k(1-q)^k$ in the quotient. This is possible because $q^\ell-1=(q-1)^\ell$. The coefficient $c_M=M!$ comes entirely from $E_M$ and is nonzero modulo $\ell$. For $0\le j,h'<\ell$ the coefficient of $q^j$ in $(1-q)^{\ell-1-h'}$ is

~~~math
 (-1)^j\binom{\ell-1-h'}j=\binom{j+h'}{h'}\pmod\ell.
~~~

The right side is a polynomial of degree $h'$ in $j$, with leading coefficient $1/h'!$. Summing these polynomials gives $D$ and proves the assertions. If $R<|B_\ell|$, interpolation from any $R+1$ forbidden classes recovers $D$ when the degree bound is given. Its degree recovers $M$. Expanding back in powers of $1-q$ then recovers all the later omission indicators up to $\ell-1$ by triangular elimination, since the diagonal entries $m!$ are invertible. In particular, prior knowledge that $M>(\ell-1)/2$ suffices if all forbidden coefficients are supplied.

There is a quantitative tolerance for errors in those coefficients. Given that the first $t$ widths were retained, every possible defect polynomial, including zero, has degree at most $R_0=\ell-t-2$ if $t\le\ell-2$. Two distinct polynomials in that range agree at at most $R_0$ points. Hence the selection through $\ell-1$ is uniquely determined from the forbidden coefficients even after $e$ erroneous readings and $z$ erased readings, provided $2e+z<|B_\ell|-R_0$. Indeed two candidate polynomials would then agree at more than $R_0$ of the unerased points.

## A mean over primes with an absolute separation

Fix $u>0$. For each prime $\ell>3$, use the threshold

~~~math
 t_\ell=\lfloor3\ell/4\rfloor,\qquad
 \lambda_\ell=\min(u,a_1,\ldots,a_{t_\ell}).
~~~

Let $b_\ell$ be the fraction of $B_\ell$ on which $z_j\ne0$ in $\mathbb F_\ell$ for this selection. Then

~~~math
 \begin{aligned}
 u\le h &\implies b_\ell=0\quad\text{for every prime }\ell>3,\\
 u>h &\implies
 \liminf_{X\to\infty}
 \frac{\sum_{X<\ell\le2X,\ \ell\ {\rm prime}} b_\ell}{\pi(2X)-\pi(X)}
 \ \ge\ \frac1{10}.
 \end{aligned}
~~~

The score inequalities give $a_m>h$, $\inf_m a_m=h$, and $a_{kj}<a_j$ for $k\ge2$. For the last inequality use the polynomial attaining $G_j$, of degree $d$, and $G_{kj}\le2^{-d(k-1)}G_j^k$ by submultiplicativity of the coefficient norm. The infimum follows by testing any fixed $P$ and bounding its score by $4^{\deg P}M(P)^m$. Consequently, if $u>h$, for every sufficiently large integer $U$ there is a strict record $M\in(U,2U]$ with $a_M<\min(u,a_1,\ldots,a_{M-1})$. Indeed, take a minimizer $j\le U$ of the prefix and multiply its index by $\lfloor U/j\rfloor+1$. Some record has occurred by that multiple. [Score bounds and the strict-record argument](quantum-modular-growth-just-beyond-the-first-missing-width.md#why-every-dyadic-interval-detects-a-drop-above-the-infimum)

Take $U=\lfloor9X/10\rfloor$. For each prime in $(M,4M/3)\cap(X,2X]$, the prefix ends strictly before $M$ and $M$ is omitted. The first omitted width $M'$ at that prime thus satisfies $3\ell/4<M'<\ell$. The polynomial bound gives $b_\ell\ge1/2$. The intersection has length at least $X/5-O(1)$. Indeed its length is the minimum of $X$, $4M/3-X$, $2X-M$ and $M/3$, each at least $X/5-O(1)$. The prime number theorem, uniformly for endpoints in $[X,2X]$, now gives at least a $1/5-o(1)$ proportion of the primes. Averaging proves the lower bound. For $u\le h$ every width is retained, so the dissection proves the other case.

Thus a limit inferior strictly below $1/10$ at **one** positive $u$ would give $h\ge u$. This is an inequality on coefficients in finite fields. The classical dissection supplies all the zeros for the full sum. Establishing that enough of them survive the selection by the actual score minima is the open arithmetic step.

## Exact persistence using only the last half of each prime interval of widths

There is a simpler criterion if all the forbidden coefficients can be tested. Use $t=(\ell-1)/2$ in the running threshold. Then, at **each** prime $\ell>3$,

~~~math
  z_j=0\ \text{for every }j\in B_\ell
  \quad\Longleftrightarrow\quad
  a_m\ge u\ \text{for every }1\le m<\ell .
~~~

Indeed any first omission in the second half gives a nonzero polynomial of degree at most $(\ell-3)/2$, fewer than the number of forbidden classes. If some $a_i<u$ already in the first half, choose $j\le t$ attaining the prefix minimum. Its multiple $(\lfloor t/j\rfloor+1)j$ lies in $(t,2t]$ and has strictly smaller score per width. There must therefore be an omission in the second half even after refreshing the threshold. If the first score below $u$ occurs in the second half, that score is omitted directly. If all scores are at least $u$, the full dissection applies.

Consequently the primes passing this test form an initial segment of the primes above three, possibly the whole set. A first fall below $u$ forces a failure at every prime strictly beyond that width. Proving full dissection at an unbounded sequence of primes for one positive $u$ suffices for a gap.

There is also a test using fewer residue classes per prime. Write $v$ for the previous prime and refresh the threshold at $v-1$ in place of $t_\ell$. Any omission before $\ell$ now has $R\le\ell-1-v$. For all large primes one may prescribe any $\ell-v$ forbidden classes in advance. Vanishing on all of them forces full selection up to $\ell-1$. If $u>h$, infinitely many prime intervals $[v,\ell)$ contain a strict record below $u$, and on that sequence a proportion $1-o(1)$ of all forbidden coefficients are nonzero. This uses $v/\ell\to1$ and gives a second sufficient inequality, namely a fixed positive fraction of surviving zeros at every sufficiently large prime with this choice of prefix.

## A family for which the congruences survive at every prime

Consider a simple undirected graph on the $d$ complex conjugates of a nontorsion unit $\alpha$, preserved by the Galois group of the splitting field. Suppose its maximum degree is $k\ge1$. Suppose at least $\theta d$ of its vertices $z$ are nonreal, lie off the unit circle, and are adjacent to $\bar z$. For an absolute constant $c>0$,

~~~math
 H=\ln M(\alpha)\ \ge\ c\,\frac{\theta^2d}{k^2\ln(2dk)} .
~~~

In particular fix $\theta_0>0$ and $A>0$. Over **all degrees**, the competitors admitting such a graph with $\theta\ge\theta_0$ and $k\le A\sqrt{d/\ln(2d)}$ have a uniform positive log-measure gap. Every width is retained for this restricted family at any threshold below that bound, so its forbidden coefficients vanish at every prime. A Galois-invariant partition yields examples of admissible graphs by joining vertices within each block. The conjugate-pair and modulus conditions must still hold. The hypotheses leave out, for example, a Salem polynomial with only two real conjugates off the unit circle.

To prove the estimate, at least $\theta d/2$ edges are of the specified conjugate-pair type, out of at most $dk/2$ edges. Some Galois orbit of edges therefore has proportion at least $\theta/k$ of that type. The map sending an edge to the product of its endpoints is equivariant. Its image consists of the $D\le dk/2$ distinct conjugates of an algebraic unit $\beta$, all with equal fiber size. At least $\theta D/k$ are real, and some is a positive real number different from one, so $\beta$ is nontorsion.

Dubickas's bound on the number of distinct real conjugates of a nontorsion unit of degree $D$ and log measure $H_\beta$ is $C\sqrt{D\ln(2D)H_\beta}$ with an absolute $C$. For sufficiently large $D$ this is the published inequality; for bounded $D$ it follows by finiteness of the nontorsion units with bounded degree and bounded measure. The absolute logarithmic height of an edge product is at most twice that of a vertex, so $H_\beta/D\le 2H/d$. Substituting and squaring proves the estimate. Since $k<d$, the stated bound on $k$ gives a positive constant depending only on $\theta_0,A$. Thus inputs in this family cannot cause a first omission for the unrestricted minimum at sufficiently small positive thresholds. [Real-root estimate, equation (5.1)](https://arxiv.org/pdf/2103.07126#page=16)
