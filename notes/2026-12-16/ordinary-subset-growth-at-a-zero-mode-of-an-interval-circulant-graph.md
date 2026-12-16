# Ordinary subset growth at a zero mode of an interval circulant graph

Let $p$ be an odd prime, $x\in\mathbb F_p^\times$ have order $r$, and $n=\lceil\log_2 p\rceil$. Write $Y_n(x)$ for the number of ordinary subset sums of the first $n$ powers of $x$ and $K_n(x)$ for the inverse collision probability of two independent fair binary sums at these positions. Then $Y_n\ge K_n$. A radius $m\ge0$ is called resonant here when

~~~math
 D_m(x)=\sum_{j=-m}^m x^j=2m+1\pmod p.                                \tag{1}
~~~

On $\mathbb Z/r\mathbb Z$, the vector with entries $x^t$ is an eigenvector of the graph Laplacian for the steps $\pm1,\ldots,\pm m$, counting steps with multiplicity. Its eigenvalue in $\mathbb F_p$ is $2m+1-D_m(x)$. Thus (1) asks for a nonconstant zero mode when $r>1$.

- At **every** sufficiently large prime with $r\ge n$, three resonant radii $m,m+k,m+l$ with $1\le k<l\le L$ imply $Y_n(x)\ge p^{c_L}$, where $c_L>0$ depends only on $L$. The starting radius $m$ is arbitrary.
- For any fixed $0<\delta\le1/2$ and $0<\theta<1/3$, a set of primes of relative density one has the following property. Three resonant radii with $\min(k,l-k)\ge\delta l$, $l<r$ and $l\le p^\theta$ force $K_n(x)\ge p^{c(\delta,\theta)}$ uniformly for a positive exponent depending only on the displayed parameters. Consequently, for each $\varepsilon>0$, more than $2L^\varepsilon$ resonant radii in any interval of diameter $1\le L<r$, $L\le p^\theta$, imply $K_n(x)\ge p^{c(\varepsilon,\theta)}$. The same density-one prime set works for all the fixed parameters in these statements.
- At **every** prime along sequences with $r\ge n$, if $q=2m+1$ is prime, $q\to\infty$, $q\le Cn$ and $m$ is resonant, then

~~~math
 \frac{\ln Y_n(x)}n\ \ge\ (2\ln2-o_C(1))\frac{\ln\ln q}{\ln q}.       \tag{2}
~~~

- For each fixed $A>0$, on a set of primes of relative density one, uniformly for all $x\ne1$ with a resonant prime length $q=2m+1\le n^A$ tending to infinity, $K_n(x)=p^{1-o(1)}$. Already at $q\ge3\sqrt{\ln n}$ one has $K_n(x)\gg p/n^{O_A(1)}$. More generally for each fixed $0<\theta<1/2$ a density-one set works for **every** resonant prime length $q\le p^\theta$ tending to infinity, with $K_n(x)\ge p^{1-2\theta-o(1)}$.

At the original logarithmic width there is a stronger conclusion valid at **every** prime. Given $C,\varepsilon>0$, more than $C_{\varepsilon}(1+L^{\varepsilon})$ resonant radii in any translated interval of diameter $L\le Cn$ imply $Y_n(x)\ge p^{c_{\varepsilon,C}}$ for all sufficiently large $p$ and $r\ge n$. This is an arithmetic restriction even on multipliers exceptional for the density-one results. It holds as well for a quadratic or generalized pentagonal polynomial evaluated against an arbitrary linear combination of $x^j$ and $x^{-j}$. The explicit estimate below also allows an error interval in the residues.

## Polynomial readings of the original frequencies at every prime

Fix $a,b\in\mathbb F_p$ not both zero, and a polynomial $f\in\mathbb F_p[T]$ of degree at most $k$ with $k\ge0$. Let $I$ be an interval of integers of diameter $1\le L$, and $E\subseteq\mathbb F_p$. Let $A$ be the indices $j\in I$ such that

~~~math
                  a x^j+b x^{-j}-f(j)\in E .
~~~

For $h\ge1$ let $hE$ be the unrestricted $h$-fold sumset, and put $B_h=(16h)^{4(2h)^4(3h+1)}$. At $n\ge256$, $r\ge n$, $L\le n$ and $g=(\ln Y_n)/n\le1/55$, for **every** integer $1\le h\le32768$ one has

~~~math
 |A|\le 4^h+
 \left(B_h |hE|(h+1)^k L^{k(k+1)/2}\right)^{1/h}.                    \tag{3}
~~~

Thus violating (3) gives the explicit positive bound $Y_n>e^{n/55}$. For arbitrary fixed $h,C$, (3) holds throughout $L\le Cn$ at all sufficiently large primes whenever $g\le c(h,C)$ for a positive constant. The coefficients, starting index and error set may all depend on $p,x$. In particular if $k,C,D$ are fixed and $E$ is any arithmetic progression of length at most $L^D$, then along every sequence with $r\ge n$, $g\to0$ and $1\ll L\le Cn$, $|A|\le L^{o(1)}$ as $L\to\infty$, uniformly in these choices. Here $|hE|\le hL^D$. A positive power density of matches to *any* fixed-degree polynomial with this tolerance therefore forces positive ordinary exponential growth at the original multiplier.

For (1) in particular take $a=x/(x-1)$, $b=-1/(x-1)$, $f(j)=2j+1$ and $E=\{0\}$. Fixing $h\ge1/\varepsilon$ proves the stated all-prime counting implication for $L\le Cn$. Taking $k=2$ in (3) permits $f(j)=j(3j-1)/2$ or any of its translates and dilations modulo $p$.

To prove (3), translate $I$ to $[0,L]$ and absorb the starting index into the coefficients $a,b,f$. To every ordered tuple $(j_1,\ldots,j_h)\in A^h$ assign the integer moments $\sum_i j_i^t$ for $1\le t\le k$ and the sum of its errors modulo $p$. The number of labels is at most $|hE|(h+1)^kL^{k(k+1)/2}$. Since the length $h$ is fixed, equality of the integer moments implies equality of the sums of $f$ in $\mathbb F_p$, including their constant terms. Take the difference polynomial $U(T)=\sum T^{j_i}-\sum T^{j'_i}$ of any two tuples with the same label. Every such $U$ satisfies $aU(x)+bU(x^{-1})=0$. Thus for every two such differences $U,V$ the Laurent polynomial

~~~math
            Q(T)=U(T)V(T^{-1})-V(T)U(T^{-1})
~~~

vanishes at both $x$ and $x^{-1}$. The polynomial $T^L Q(T)$ has degree at most $2L$ and coefficient one-norm at most $8h^2$.

Under the explicit slow-growth assumptions there is a monic irreducible reciprocal marked unit polynomial $P$ of degree $d\le(\ln p)/12$ with a nontorsion root $\alpha$ and log measure $H<3/160$. If $T^L Q$ does not vanish at $\alpha$, its nonzero integer norm is divisible by $p^2$ since multiplication modulo $P$ has two distinct scalar zeros modulo $p$. But

~~~math
 d\ln(8h^2)+2LH\le(33\ln2/12)\ln p+3n/80<2\ln p .
~~~

This proves $Q(\alpha)=0$ for all the minors simultaneously, including when their number is large. For fixed $h,C$ use instead $H\le g+O(e^{-c/g})$, $d/n\ll g/\ln(1/g)$ and choose $c(h,C)$ sufficiently small. The same argument in fact reaches $L\le(1-\eta)\ln p/g$ for fixed $h$, $0<\eta<1$ along any sequence $g\to0$. [Fixed constants for the marked inverse](four-odd-coefficients-and-binary-growth-at-the-original-prime.md) · [Measured inverse and degree estimate](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

There is now a single nonzero algebraic number $z$ such that $z U(\alpha)=U(\alpha^{-1})$ for all the differences. If one difference is nonzero at $\alpha$, take the ratio of its two evaluations; reciprocity guarantees both are nonzero, and the vanishing minors give the identity for all others. If every difference vanishes at $\alpha$, they all vanish at $\alpha^{-1}$ by reciprocity and one may take $z=1$. Hence the number of different sums of $h$ values $z\alpha^j-\alpha^{-j}$ with $j\in A$ is at most the number of labels.

For the reverse bound, build tuples successively whose $2h$ individual summands $z\alpha^{j_i},-\alpha^{-j_i}$ contain no nonempty zero subsum. After $v$ choices there are at most $4^v$ previous subsums. For a fixed such value, adjoining only the first new term or only the second rules out at most one next value of $\alpha^j$ each. Adjoining both rules out at most two by a quadratic equation. Since $\alpha$ is nontorsion, at most $4^{v+1}\le4^h$ next indices are forbidden. At least $(|A|-4^h)_+^h$ ordered tuples survive. At a fixed resulting sum $w\ne0$ the vectors $(\alpha^{j_1},\alpha^{-j_1},\ldots,\alpha^{j_h},\alpha^{-j_h})$ lie in a multiplicative group of rank $h$. They are nondegenerate solutions of a $2h$-term unit equation with coefficients $z/w,-1/w$ repeated. Amoroso and Viada's bound for such solutions gives at most $B_h$ vectors, and each determines its ordered tuple. Combining both bounds proves (3). [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

## Three nearby radii and a restriction at each individual mark

Let $A_j(T)=\sum_{i=1}^j T^i$, $B_j(T)=A_j(T^{-1})$, and $\Delta=A_k B_l-A_l B_k$. Subtracting (1) at the first radius from the two later equalities gives $A_j(x)x^m+B_j(x)x^{-m}=2j$ for $j=k,l$. Eliminating the two unknowns and using their product one gives the Laurent relation

~~~math
 R_{k,l}(x)=0,\qquad
 R_{k,l}(T)=\Delta^2-4(kB_l-lB_k)(lA_k-kA_l).
~~~

In fact multiplying the two equations by their adjugate proves the identity even if $\Delta(x)=0$. At infinity $\Delta$ has leading term $-T^{l-1}$, and the second term of $R$ has degree at most $l-1$. Thus $R$ has leading term $T^{2l-2}$. Inversion fixes $R$ by the formula, so $T^{2l-2}R$ is monic integral with constant one. At bounded $L$ there are finitely many resulting irreducible factors. For $r\ge n\to\infty$ no marked factor can be cyclotomic, since its order would be bounded. For each remaining factor take a root $\alpha$ of degree $d$ and log measure $H>0$. Equalities of native and modular words agree through $b=\lfloor \ln p/(2(1+H))\rfloor$ for large $p$. Indeed a nonzero signed difference has absolute norm at most $b^d e^{(b-1)H}<p$. The native support has log size at least $b(1-e^{-2H})/2$. Taking the minimum over the finite list proves the first claim. [Native bound for the largest binary atom](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md)

There is a separate restriction on the possible radii at *every* mark. The resonant radii in $0\le m<(r-1)/2$ form a Sidon set, in the sense that each positive difference is realized by at most one pair. Indeed for a pair $m,m+k$ one has $A_k(x)z+B_k(x)/z=2k$ with $z=x^m$. The quadratic has product of roots $B_k(x)/A_k(x)=x^{-k-1}$ since $0<k<r$. Two distinct starting radii $m_1,m_2$ for this difference would force $r\mid m_1+m_2+k+1$, an integer strictly between zero and $r$ in the stated interval.

## Three radii with growing gaps

The preceding elimination also controls unbounded, comparable gaps. The Laurent polynomial $(T-1)^4 R_{k,l}(T)$ has width $4l$, at most $54$ nonzero coefficients, and top gap at least $\min(k,l-k)$. Indeed

~~~math
 (T-1)^2\Delta=T(T^k-1)(T^l-1)(T^{-l}-T^{-k}).
~~~

The square has leading exponent $2l+2$ and top gap at least $\min(k,l-k)$. It is the product of three squared binomials up to a monomial, giving at most $27$ terms. The other part, after clearing denominators, is a monomial times $(T-1)^2$ times two trinomials. Its top exponent is at most $l+3$. The bottom exponent of the full expression is $2-2l$ by reciprocity of $R$. The coefficient-independent end-gap estimate now gives a constant $H_\delta>0$ such that *every* nontorsion irreducible unit factor of $R$ has log measure at least $H_\delta$ when $\min(k,l-k)\ge\delta l$. In the cited inequality one uses the term count $54$ and fractional end gap $\delta/4$. [Uniform measure bound from an end gap of a fixed-term polynomial](../../research/lehmer-mahler-measure/coefficient-independent-end-gaps-for-factors-of-sparse-polynomials.md)

Every unit-circle root $t$ of $R$ has $t^k=1$, $t^l=1$ or $t^{l-k}=1$. Indeed, away from these three conditions $\Delta(t)\ne0$. The elimination then gives $z\ne0$ such that $A_j(t)z+\overline{A_j(t)}/z=2j$ for $j=k,l$. If $|z|=1$, the second equation would require $|A_l(t)|=l$, forcing $t=1$ since $l\ge2$. If $z=\rho e^{i\psi}$ with $\rho\ne1$, the imaginary parts force $A_k(t)e^{i\psi}$ and $A_l(t)e^{i\psi}$ both real, so $\Delta(t)=0$ after all. A cyclotomic factor at any modular mark therefore forces $x$ to have order at most $l$. The assumption $r>l$ removes all such factors.

For completeness choose $R_0=(2X)^\theta$ on the dyad $X<p\le2X$. Draw $U$ as in the final section. For each $1\le k<l\le R_0$, count the dyadic divisors of the nonzero resultants $\operatorname{Res}(P,U)$ over the distinct irreducible factors $P$ of $T^{2l-2}R_{k,l}$ that do not divide $U$. The total log-norm at each pair is at most

~~~math
 (4l-4)\ln n+n\ln(20k^2l^2).
~~~

This uses $\|R_{k,l}\|_1\le20k^2l^2$ and multiplicativity of Mahler measure. Division by $\ln X$ and summation give an expected count $O(R_0^3\ln n/n+R_0^2\ln(2R_0))$. As in the final section, outside $O(X/n^2)$ primes the probability that *any* pair counts the input prime is $p^{-1+3\theta}n^{O(1)}$. At each marked triple pick one factor vanishing at $x$ modulo $p$. It is a nontorsion unit polynomial with $H\ge H_\delta$. Its native fair collision probability is at most $\exp[-n(1-e^{-2H_\delta})/2]$ by the native atom bound. Adding the exceptional probability proves the claim for any

~~~math
       0<c(\delta,\theta)<\min\{(1-e^{-2H_\delta})/(2\ln2),1-3\theta\}.
~~~

To obtain a single prime set, perform Markov's estimate for every dyadic cutoff $R_0$ from $2$ through $4X$. At each cutoff discard a prime only if its probability of being counted exceeds $n^4/X$ times the displayed bound for the expected count, with a fixed absolute multiplier covering its implied constant. At most $X/n^4$ primes are discarded per cutoff, and there are $O(n)$ cutoffs. For an arbitrary maximum gap use the next dyadic cutoff. This gives the claimed powers of $p$ and polynomial losses for every fixed $\theta$ on one prime set, independently of $\delta$.

For the count in an arbitrary translated interval, let $A$ be its set of resonant radii. If $A$ has no three with comparable gaps of ratio $\delta$, take the least and greatest radii of any cluster of diameter $D\ge1$. Each member must lie in one of two endpoint intervals of diameter at most $\delta D$. After $\lfloor\ln L/\ln(1/\delta)\rfloor+1$ repetitions every remaining cluster contains at most one integer. Hence $|A|\le2L^{\ln2/\ln(1/\delta)}$. Choose $0<\delta\le1/2$ with $\ln2/\ln(1/\delta)\le\varepsilon$. This proves the asserted implication and improves the Sidon bound for slow marks. In particular, along any sequence of marked multipliers at the retained primes with $\ln K_n(x)=o(\ln p)$, for fixed $\theta<1/3$ and any growing $L<r$, $L\le p^\theta$, the maximal cardinality in such an interval is $L^{o(1)}$.

For example, at $p=11$ the element $x=6$ has order ten and satisfies $x^2+3x+1=0$. The radius two is resonant since $W_5=(T-1)^3(T^2+3T+1)$. The radii $109,110,112$ are all resonant: the two sides of (1) together are periodic of period $pr=110$, and $D_{109}=D_{9}=-1$ in $\mathbb F_{11}$.

## The unique factor at a prime interval length

For odd $q=2m+1$ define $W_q(T)=T^q-1-qT^m(T-1)$. For $x\ne1$, (1) says exactly $W_q(x)=0$. Over the integers divide out $(T-1)^3$ and write $P_q=W_q/(T-1)^3$. For prime $q\ge5$ it is irreducible of degree $q-3$. In fact the coefficients of $W_q(1+T)$ below the leading term are divisible by $q$, its coefficients through degree two vanish, and its cubic coefficient equals

~~~math
 {q\choose 3}-q{m\choose 2}=q m(m+1)/6 .
~~~

This has $q$-adic valuation one since $q\ge5$. Thus $P_q(1+T)$ is Eisenstein. The factor $P_q$ is monic reciprocal with constant one. Its complex roots all lie off the unit circle. For $0<t<\pi$ one has $|\sin(qt)|<q\sin t$ by the strict triangle inequality for the $q$ consecutive phases; the other possible point $T=1$ is already removed with exact multiplicity three.

In fact $M(P_q)=q\exp(-c_*/q+o(1/q))$ for an absolute constant $c_*>0$. This asymptotic holds for the full quotient at all odd lengths $q\to\infty$. To see it set $u_q(t)=\sin(qt)/(q\sin t)$ and $h(v)=-\ln(1-v)-v$. On writing $T=e^{2it}$, Jensen's formula and $\int_0^\pi\ln(2\sin t)dt=0$ give

~~~math
 q(\ln q-\ln M(P_q))=
  1+\frac2\pi\int_0^{q\pi/2}h\big(u_q(s/q)\big)\,ds
  \longrightarrow 1+\frac2\pi\int_0^\infty h(\sin s/s)\,ds=c_* .
~~~

Here $\int_0^\pi u_q(t)dt=\pi/q$ by the finite cosine expansion and $u_q(\pi-t)=u_q(t)$. For $s\le2$ that expansion gives $1-u_q(s/q)\ge(1-q^{-2})s^2/12$ by $1-\cos y\ge y^2/4$ for $|y|\le2$. Thus $h$ is bounded there by an integrable multiple of $1+|\ln s|$. At $2\le s\le q\pi/2$, $|u_q(s/q)|\le\pi/(2s)\le\pi/4$, giving the majorant $O(s^{-2})$. These estimates justify dominated convergence. The integrand in the limit is nonnegative. [Jensen's formula for Mahler measure](https://encyclopediaofmath.org/wiki/Lehmer_conjecture)

## A bound that retains exceptional input primes

It suffices for (2) to consider subsequences with $g=(\ln Y_n)/n\to0$. The measured inverse at the original mark gives a nontorsion irreducible unit polynomial $P$ vanishing at $x$ with $H=\ln M(P)\le g+O(e^{-c/g})$ and degree $d\le (1+o(1))ng/\ln(1/g)$. For sufficiently small $g$ it is reciprocal by Smyth's bound. Therefore $x^{-1}$ is also a scalar root, distinct from $x$ since $r\ge n$. The resultant of $P$ and $W_q$ is nonzero: the only factors of $W_q$ are $T-1$ and $P_q$, whose measure tends to infinity. Multiplication by $W_q$ in $\mathbb Z[T]/(P)$ has cokernel modulo $p$ mapping onto both residue evaluations, so the resultant is divisible by $p^2$. Its absolute value is at most $(2q+2)^d e^{qH}$ by multiplying the coefficient bound over the conjugates. [Measured inverse and degree estimate](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

Consequently $2\ln2-o(1)\le (1+o(1))g\ln(2q+2)/\ln(1/g)+Cg+o(1)$. For each fixed $a<2\ln2$, putting $g\le a\ln\ln q/\ln q$ on the right would give an upper bound $a+o(1)$ by monotonicity of $g/\ln(1/g)$ near zero. This proves (2).

## Near-full growth at the remaining input primes of density one

Fix a dyad $X=2^{n-1}<p\le2X$. Draw the difference $U$ of two independent fair binary words of width $n$. For a prime length $q$ the event $P_q\mid U$, including $U=0$, has probability $c_n(P_q)$, the native fair collision probability at a root of $P_q$. At every root modulo any prime $p$, this event always gives a collision. For the other draws, the nonzero integral resultant obeys

~~~math
 \ln|\operatorname{Res}(P_q,U)|\le (q-3)\ln n+n\ln(2q+2).
~~~

Count the dyadic primes dividing at least one such nonzero resultant, allowing all prime lengths up to a cutoff $R$. The expected count is $O(R^2\ln n/n+R\ln(2R))$, by dividing the log-norm bound by $\ln X$ and summing over $q$. For a dyadic prime let $b_p$ be the probability it is so counted. The collision probability at **every** marked root of $P_q$ is at most $c_n(P_q)+b_p$, simultaneously for every $5\le q\le R$. Markov's inequality therefore gives $b_p\le n^{O_A(1)}/p$ for $R=n^A$ outside $O(X/n^2)$ primes. With $R=(2X)^\theta$ the corresponding estimate is $b_p\le p^{-1+2\theta}n^{O(1)}$ with the same exception count. Applying the preceding dyadic-cutoff argument also to this expected count gives a single density-one set for both families and all fixed exponents.

The native Gaussian estimate gives $c_n(P_q)\le 2^{-n}(\sum_{j\in\mathbb Z}2^{-M(P_q)^2 j^2})^n$. Along $q\to\infty$ this is $2^{-n+o(n)}$ uniformly. For $q\ge3\sqrt{\ln n}$ and large $n$ we have $M(P_q)\ge q/2$, so $n2^{-M(P_q)^2}=o(1)$ and $c_n(P_q)\le (1+o(1))2^{-n}$. Substituting in the estimates for $b_p$ proves the asserted bounds for $K_n$. The existence of a resonant length or cluster at an arbitrary high-order multiplier is a separate arithmetic condition. [Native Gaussian bound for the ordinary fair word](../../research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md)
