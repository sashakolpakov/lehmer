# The common integer factors of two random binary collisions

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit. Suppose $P$ divides a nonzero signed polynomial, meaning one with coefficients in $`\{-1,0,1\}`$. Let $G_P$ be the monic gcd over $\mathbb Q[X]$ of all such nonzero multiples after stripping powers of $X$. It has integer coefficients and unit constant term. Independently sample two rows $W_1,W_2$. Each row is the difference $U-V$ of two independent fair binary words of length $n$, read as polynomials. Condition on $P\mid W_i$ separately in both rows. This samples actual pairs of words with equal subset sums at a root of $P$, with their original probabilities.

With probability $1-O_P(1/n)$ both rows are nonzero and their monic gcd after stripping powers of $X$ **equals $G_P$ exactly**, with multiplicities. For every fixed integer $l\ge1$, the probability of a zero row or of an extra common irreducible factor of degree at least $l$ is $O_{P,l}(n^{-l})$. An extra copy of a forced factor counts. In particular, after discarding the two linear factors $X-1$ and $X+1$ as well, the error is $O_P(n^{-2})$.

The conditioning can have exponentially small probability. The proof below works inside that event. For the classical common-root problem without conditioning, Kozma and Zeitouni give an asymptotic for two independent random sign polynomials. [Kozma and Zeitouni](https://arxiv.org/abs/1109.2316)

## A bound using only the width and size of signed relations

Choose a finite collection of signed multiples whose normalized gcd is $G_P$. Such a collection exists by taking one nonzero multiple and then minimizing the multiplicity of each of its irreducible factors. Normalize the words by removing initial powers of $X$. Write $w$ for their maximum width, $s$ for their maximum number of nonzero coefficients, and set

~~~math
 N=n-w+1,\qquad T=\frac{N}{(1+s(s-1))4^s}.
~~~

Assume $N>0$. For any monic irreducible $Q\ne X$ in $\mathbb Z[X]$ of positive degree and $v$ its multiplicity in $G_P$, and for $1\le k\le\min(N,\deg Q)$, a single row satisfies

~~~math
 \Pr\big(Q^{v+1}\mid W\ \big|\ P\mid W\big)
     \le \min\!\left(1,\left(\frac{\pi k}{T}\right)^{k/2}\right).        \tag{1}
~~~

Choose a word $L$ from the collection with $Q$-multiplicity exactly $v$. On its occupied positions there are two complementary binary patterns $a,b$ giving difference $L$. They have the same endpoint modulo $P$. At each shift $0\le j<N$, either binary row can exchange these two patterns without changing the conditioning event.

Work in the free abelian group $\Lambda=\mathbb Z[X]/Q^{v+1}$ and take a character $\chi$ on its compact dual, written additively with values in $\mathbb R/\mathbb Z$. At shift $j$, put $u_j=|\cos(\pi\chi(X^j L))|$. For any set $J$ of shifts whose occupied positions are disjoint, conditioning on which pattern pairs can be exchanged in the two words leaves the orientation of each available pair fair and independent. More precisely, keep the bits outside the chosen sites, and inside each translated support keep each row's pattern up to the exchange $a\leftrightarrow b$. The native endpoint of each row is then fixed. If either word has an available exchange at $j$, averaging over its orientation bounds the character magnitude by $u_j$.

For any $B\subseteq J$ the conditional probability of having no exchange in either word at any shift of $B$ is at most $(1-4^{-s})^{|B|}$. To see this, expose the successive events of no exchange, always keeping the native equality as a condition. Before imposing native equality, the earlier avoidances restrict the two words independently and identically, and leave the current sites fresh. The endpoint difference from the remaining sites has its largest atom at zero by Cauchy–Schwarz. Native equality therefore has probability at most this zero atom, whereas the event that both current patterns are $a$ and native equality holds has probability at least $4^{-s}$ times this atom. This proves the conditional bound by iteration.

Select a subset of $J$ independently, including shift $j$ with probability $1-u_j$. Avoidance on that random subset gives the characteristic-function bound $\prod_{j\in J}(1-4^{-s}(1-u_j))$. The overlap graph on all starts has maximum degree at most $s(s-1)$, by the nonzero differences of two occupied positions of $L$. Color it greedily. One color accounts for at least $1/(1+s(s-1))$ of the sum of $1-u_j$ over all starts. Consequently

~~~math
 \left|\mathbb E\left[e^{2\pi i\chi(W)}\mid P\mid W\right]\right|
 \le \exp\!\left(-\frac{T}{N}\sum_{j=0}^{N-1}(1-u_j)\right).            \tag{2}
~~~

Any $k$ consecutive $X^jL$ in $\Lambda$ are rationally independent. A dependence would force a polynomial of degree below $k$ to be divisible by $Q$, since $X$ is coprime to $Q$ and $L$ has exact multiplicity $v$. In particular, evaluation of a Haar character on those $k$ vectors gives Haar measure on the full $k$-torus. This follows, for example, by checking every nonconstant Fourier character on that torus.

Take $b=\lfloor N/k\rfloor$ full consecutive groups of $k$ shifts and discard the rest in (2). Fourier inversion bounds the desired atom by the integral of the right side. Hölder's inequality with $b$ equal exponents and the independent torus coordinates within each group bound this integral by

~~~math
 \left(\int_0^1 \exp\!\left(-\frac{Tb}{N}(1-|\cos\pi x|)\right)\,dx\right)^k.
~~~

On $[0,1]$ we have $`1-|\cos\pi x|\ge2\,\mathrm{dist}(x,\mathbb Z)^2`$. Integrating the resulting Gaussian and using $b\ge N/(2k)$ gives (1).

## All degrees and a uniform square-width consequence

Fix $l\ge1$ and an integer $k>l$. Let $B_{l,k}$ bound the number of possible irreducible factors with degrees between $l$ and $k-1$ of normalized signed words of any width. This is an absolute finite number. Every root of such a word has modulus less than two by comparison of its leading term with the others, so each degree-$`j`$ monic factor has coefficient magnitudes at most $3^j$. Two independent rows thus pay the square of (1) for each of these bounded-degree factors. For factors of degree at least $k$, expose the first nonzero row. It offers at most $n$ possible irreducibles, each tested on the second row by (1). A zero row is also divisible to excess by any chosen monic irreducible of degree $k$ with nonzero constant coefficient. Thus, for $N\ge k$, the probability in the degree-$`l`$ assertion is at most

~~~math
 B_{l,k}\left(\frac{\pi l}{T}\right)^l+
       (n+2)\left(\frac{\pi k}{T}\right)^{k/2}.                           \tag{3}
~~~

Taking $k=2l+2$ proves the claimed $O_{P,l}(n^{-l})$. If the source varies and $T\ge n^\eta$ for any fixed $\eta>0$, choose a fixed integer $k>2+2/\eta$ in (3) with $l=1$. The probability of any discrepancy is $O_\eta(1/T)$, uniformly in the degree and in $P$.

For example, suppose $P$ itself is signed, of degree $d$, with at most $(1-\delta)\log_2 d$ occupied positions for some fixed $0<\delta<1$. Use $P$ as the only witness. At exactly $n=d^2$, one has $G_P=P$ and $T\gg d^{2\delta}/(\ln d)^2$. Thus the common gcd of the two conditioned collisions, after removing $X$, is exactly $P$ with probability $1-O_\delta((\ln d)^2/d^{2\delta})$. This is an unconditional conclusion for this class at a single finite width.

## The leading error at the golden ratio

For $P=X^2-X-1$ the probability of a zero row or a common gcd different from $P$ after stripping $X$ is asymptotic to

~~~math
 \frac{1}{\pi v n}=\frac{0.8890789152\ldots}{n},\qquad v=0.3580220841\ldots . \tag{4}
~~~

This includes the effects of both possible rational unit roots, $1$ and $-1$. Their single-row conditional probabilities agree at every width. The generating function in $z$ for the native return counts marked by $u^{W(1)}$ or by $u^{W(-1)}$ is the same rational function

~~~math
 C(z,u)=\frac{(1-2uz^2)(1-2u^{-1}z^2)}
 {1-2z+4z^4-4z^5+(3z^3-2z^2)(u+u^{-1})}.
~~~

The counts include the binary multiplicity of each difference. In the quotient-coefficient automaton for $P$ the two preceding coefficients $(a,b)$ move to $(b,a-b-e)$ on digit $e$, whose weight is $2-|e|$. The coefficient bound for a signed multiple restricts $a,b$ to $`\{-1,0,1\}`$. The states on return paths are $(-1,0),(0,-1),(0,0),(0,1),(1,0)$ in that order. With transition matrix

~~~math
 B(u)=\begin{pmatrix}0&2&u^{-1}&0&0\\u&0&0&0&0\\0&u&2&u^{-1}&0
                \\0&0&0&0&u^{-1}\\0&0&u&2&0\end{pmatrix},
~~~

the two generating functions are respectively the middle diagonal entry of $(I-zB(u))^{-1}$ and of $(I-z^2B(u)B(1/u))^{-1}(I+zB(u))$. Cramer's rule gives the displayed $C$ in both cases. For example, at width 12 there are 34,576 pairs with $P\mid W$, of which 7,974 have $W(1)=0$, and the same count have $W(-1)=0$. [Quotient bound and counting automaton](../2026-12-14/the-exact-exponential-rate-of-a-gcd-with-one-short-random-word.md#an-exact-short-row-rate)

Put $D(z)=1-2z-2z^2+2z^3$ and let $r$ be its smallest positive zero. At $u=1$ the denominator before cancellation is $(1-2z^2)D(z)$. Its unique smallest-modulus zero is $r\in(0.40,0.41)$, simple. Indeed the other two zeros of $D$ lie in $(-1,-0.8)$ and $(1,2)$ by signs. The numerator is nonzero at $r$. Thus for $u=e^t$ near one the dominant pole is a simple analytic function $r(t)$, with the coefficient given by its residue times $r(t)^{-n}$ with an exponentially smaller error uniformly near zero. This follows by subtracting that pole and bounding on a fixed larger circle. Symmetry gives $r'(0)=0$. Implicit differentiation of the denominator gives

~~~math
  v=-r''(0)/r=\frac{2(3r^2-2r)}{(1-2r^2)D'(r)}>0.
~~~

Taking $t=iy/\sqrt n$ shows that the native conditional characteristic function at that argument tends to $e^{-v y^2/2}$. Moreover (2), applied to $P$ as its own signed witness and $Q=X\mp1$, gives the bound $\exp[-c n(1-|\cos(t_0/2)|)]$ at every real angular argument $t_0\in[-\pi,\pi]$ and all sufficiently large $n$. Here $|X^jP(\pm1)|=1$ upon evaluation. Gaussian domination in Fourier inversion after scaling $t_0=y/\sqrt n$ proves that the conditional probability of $W(\pm1)=0$ is asymptotic to $(2\pi v n)^{-1/2}$.

For both roots to occur in one row, apply the proof of (1) with quotient $X^2-1$ and $k=2$. The two consecutive translates of $P$ remain independent there since $P$ is coprime to this quotient. Thus the two-root intersection has probability $O(1/n)$ in one row and $O(1/n^2)$ in both. All other extra irreducibles have degree at least two and cost $O(1/n^2)$ by (3). Adding the two leading terms proves (4).

## A counting problem with exactly one noncyclotomic factor

Drop the conditioning. Let $E_n$ be the event that both rows are nonzero and their monic gcd, after removing powers of $X$ and all cyclotomic factors, is **one irreducible polynomial with multiplicity one**. For a nontorsion unit polynomial $P$ write $q_n(P)=\Pr(P\mid W)$ and $h_2(P)=\lim_n -n^{-1}\ln q_n(P)$. Put $\gamma=\inf_P h_2(P)$. Then

~~~math
                 \lim_{n\to\infty}-\frac1n\ln\Pr(E_n)=2\gamma.          \tag{5}
~~~

In particular a positive exponential upper bound on this unconditioned event suffices for the full cyclic subset-sum growth problem. Each test in $E_n$ uses only the four independent binary words, with no designated polynomial or root.

The event of at least one common nontorsion factor already has rate $2\gamma$, giving the lower bound for the rate in (5). For the converse it is enough to approach $\gamma$ with sources whose $G_P$ has one simple noncyclotomic factor. Here it matters that the selection preserves the collision exponent. We give the argument. [Unrestricted two-row rate](two-equal-binary-collisions-with-a-prescribed-gcd-modulo-two.md) · [Connection of the positive exponent to cyclic sums](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md)

Write $H(P)=\log M(P)$. The binary atom bound and the embedding-box count give $I(H(P))\le h_2(P)\le H(P)$, with $I$ increasing and $I(2u)>u$ for $0<u\le(\ln3)/2$. The degree-ten Lehmer example gives $\gamma<\ln(6/5)<I((\ln3)/2)$, using $I(s)>s/2$ through $s=\ln3$. Thus a source sufficiently close to the infimum satisfies $0<H(P)<(\ln3)/2$, has $h_2(P)<\ln2$ and has a nonzero signed multiple. Choose an irreducible factor $Q$ of $G_P$ of least positive logarithmic measure $u$. Then every $P$-return is a $Q$-return, so $h_2(Q)\le h_2(P)$ and $G_Q\mid G_P$. Also $G_Q$-returns and $Q$-returns coincide. If $G_Q$ had another noncyclotomic factor or a second copy of $Q$, then $H(G_Q)\ge2u$ by minimality. The atom bound at $G_Q$ would imply $h_2(Q)\ge I(2u)>u$, contradicting the embedding upper bound $h_2(Q)\le u$. Therefore the noncyclotomic part of $G_Q$ is exactly $Q$. [Atom and isolation inequalities](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md)

Condition both rows to return at this fixed $Q$. By (3), $E_n$ then has probability $1-O_Q(1/n)$. Hence its unconditioned probability is at least $q_n(Q)^2(1-O_Q(1/n))$. Taking limits and approaching $\gamma$ proves (5). The selection also preserves any prescribed diverging upper cap on the degree of the single surviving factor in (5), since the lower bound uses one fixed source at a time. Positivity of $\gamma$ for all sources is still open.
