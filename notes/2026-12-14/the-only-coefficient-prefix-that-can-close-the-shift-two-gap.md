# The only coefficient prefix that can close the shift-two gap

Let $P$ be the monic minimal polynomial of a Pisot number $\theta$, and put $`P^*(z)=z^{\deg P}P(1/z)`$. Form the integer power series

~~~math
        f(z)=\mathop{\mathrm{sgn}}(P(0))\,P(z)/P^*(z).
~~~

There is a computable constant $g>1$ such that every noncyclotomic factor of either shift-two host below has Mahler measure at least $g$, uniformly in $P$. The proof reduces the infinitely many possible degrees to a finite coefficient search.

Among noncyclotomic factors of $`T^2P\pm P^*`$, let $\tau$ denote the positive exterior root. Each such factor has measure $\tau$. Both signs and seeds of unbounded degree are allowed.

**Localization.** If $\tau_i\to1$, the associated seeds satisfy $\theta_i\to2$ and for each fixed $N$, eventually

~~~math
              f_i(z)\equiv(1-2z)^{-1}\pmod{z^N}.
~~~

The converse holds for a sequence with these increasingly long prefixes provided a noncyclotomic factor occurs for the sign $`\mathop{\mathrm{sgn}}(P(0))`$. More quantitatively, if the first $N$ coefficients match, such a factor satisfies, for $N\ge3$ and $l=N+1$,

~~~math
    (\tau-1)^2/\tau \ \le\ 6/((l-1)(l-2)-3).
~~~

For every fixed $N$ there is a **computable** positive gap over all seeds which fail this one prefix test. No bound uniform in $N$ is assumed.

Consequently a uniform shift-two gap is equivalent to the following coefficient assertion. **There is a single $N$ such that every Pisot minimal polynomial $P$ passing the displayed congruence has**

~~~math
              P(0)=-1,\qquad 2P'(1)-(\deg P-2)P(1)\ge0.
~~~

The first-crossing argument below proves that $N=900000000000$ suffices. A second proof reduces the cutoff to $N=60000000$. Thus all shifts of at least two admit a computable positive gap across both signs and every Pisot seed. The exact shift-two minimum is still undetermined. [Shorter cutoff by sums of Gram vectors](a-finite-prefix-cutoff-for-all-pisot-shifts-of-order-two.md) · [Exact census outside the first two dyadic digits](the-exact-shift-two-minimum-for-nonunit-pisot-seeds.md) · [Regular seeds and all seeds through 1.933](the-exact-shift-two-minimum-for-regular-pisot-seeds.md)

## A positive matrix at a finite exterior root

The sign $`-\mathop{\mathrm{sgn}}(P(0))`$ gives a root at least $\theta$, hence above the smallest Pisot number. For the other sign, $a=1/\tau$ is the unique simple disk zero of $1+z^2 f$. This follows by Rouché and conjugate pairing, or by the standard Pisot construction. A reciprocal Pisot seed contributes only its own exterior root and can be set aside. Write

~~~math
      G=(1+z^2 f)^{-1}=\sum_{j\ge0}m_j z^j,\qquad
      m_{-j}=m_j,\quad m_0=1,\quad m_1=0 .
~~~

Put $c=\tau+\tau^{-1}$. The sequence $v_j(c)=cm_j-m_{j-1}-m_{j+1}$ is positive definite in the sense that **every** Toeplitz matrix $(v_{i-j}(c))_{0\le i,j<L}$ is positive semidefinite.

To prove it, replace $f$ by $u f$ for $0<u<1$, and use subscripts $u$ for the resulting $G$ and $m_j$. The denominator $`P^*+u z^2\mathop{\mathrm{sgn}}(P(0))P`$ has one disk zero by strict Rouché. It is real, simple and stays positive by continuity from the positive zero of $`P^*`$, since zero itself is never a root. Denote it by $a_u$ and set $c_u=a_u+a_u^{-1}$. The function

~~~math
 H_u(z)=(c_u-z-z^{-1})(2G_u(z)-1)+z^{-1}-z
~~~

is analytic on the closed disk. The first factor cancels the pole at $a_u$ and the correction cancels the pole at zero. On the circle the correction has zero real part, the first factor is positive and $\Re(2G_u-1)=(1-u^2)/|1+uz^2 f|^2>0$. Expanding $H_u$ gives constant $v_0(c_u)$ and subsequent coefficients $2v_j(c_u)$ using the moments of $G_u$. Integration against a squared trigonometric polynomial proves the matrix bound. As $u\uparrow1$, $a_u\to a$ because $a$ is a simple interior zero. Taking the limit proves the assertion.

For a matching dyadic prefix, $G$ agrees through degree $N+1$ with $(1-2z)/(1-z)^2$, so $m_j=1-j$ for $1\le j\le N+1$. Testing the length $l=N+1$ Toeplitz form on the vector of ones gives

~~~math
 0\le lc-(c-2)l(l-1)(l-2)/3.
~~~

Here $v_0=c$ and $v_j=-(c-2)(j-1)$ for $1\le j<l$. This proves the quantitative converse with $l=N+1$.

## What the integral limiting matrices permit

The seed sizes in a sequence with $\tau_i\to1$ are bounded. Indeed $\tau_i\le\theta_i$ for the relevant sign unless $`P^*(\theta_i)=0`$. If $\theta_i>\tau_i$, bounding the interior conjugate factors of $`|P^*(\tau_i)/P(\tau_i)|`$ by one gives $\theta_i\le\tau_i+1+\tau_i^{-1}$. Thus one may use a fixed seed bound, for example four. The Dufresnoy–Pisot compactness theorem gives a coefficientwise convergent subsequence with rational limit $f=A/Q$, with integer polynomials in lowest terms and $Q(0)=1$. A limit of distinct terminal functions belongs to Boyd's derived class: it has a positive simple disk pole, and $|A|<|Q|$ except at finitely many points of the unit circle. Distinctness can be imposed since finitely many seeds give finitely many outputs. [Boyd, §§2–3](https://doi.org/10.1090/S0025-5718-1978-0491587-8) · [Boyd and Mauldin on rational limits](https://sites.math.unt.edu/~mauldin/papers/no95.pdf#page=2)

At the limit the integers $v_j=v_j(2)$ are Fourier coefficients of a positive even measure $\mu$ on the circle of mass two, by the Toeplitz bound and the Herglotz theorem. Its generating function is rational by the formulas above. Hence $|v_j|\le2$ and the finite alphabet and constant-coefficient recurrence make the sequence eventually periodic. The absolutely continuous part has positive density almost everywhere. Indeed the analytic function with expansion $v_0+2\sum_{j\ge1}v_j z^j$ is the rational function

~~~math
 (2-z-z^{-1})\left(2Q/(Q+z^2 A)-1\right)+z^{-1}-z .
~~~

On arcs away from its finitely many singularities its real part is the density relative to circle probability measure. There it equals $|1-z|^2(|Q|^2-|A|^2)/|Q+z^2 A|^2$. This argument also applies to any infinite admissible coefficient path whose matrices at $c=2$ pass.

There are only three possibilities for the positive-index generating function $V(z)=\sum_{j\ge1}v_j z^j$, given by

~~~math
                 0,\qquad s z^k,\qquad
                 s z^k/(1-s z^k),\qquad k\ge1,\quad s\in\{-1,1\}.
~~~

To see this, take an eventual period $h$. Evenness makes $(z^h-1)\mu$ have only finitely many nonzero Fourier coefficients. Its singular part vanishes, so the singular part of $\mu$ is concentrated on the $h$-th roots of unity. The coefficients of that atomic measure are integers, by taking limits in each residue class and using Riemann–Lebesgue on the continuous density. If present its mass is one, since the density has positive mass and the total is two. The remaining density then has mass one and every nonconstant Fourier coefficient has absolute value strictly below one, hence vanishes. The atomic probability has Fourier coefficients in $`\{0,1,-1\}`$. Where their absolute values equal one, the corresponding character is constant on the support. These indices form a subgroup $k\mathbb Z$ with $k\mid h$ and the common values are $s^{j/k}$ there. This gives the third series.

With no atomic part, the coefficients tend to zero and thus eventually vanish. The density is a nonnegative trigonometric polynomial. If its largest positive frequency is $k$, use Fejér–Riesz to write it as $|b_0+\cdots+b_k z^k|^2$. Then

~~~math
 2=\sum_{j=0}^k |b_j|^2\ge |b_0|^2+|b_k|^2\ge2|v_k|\ge2 .
~~~

Equality leaves only the two endpoint coefficients. The constant density gives the first series. [Fejér–Riesz factorization](https://uva.theopenscholar.com/files/james-rovnyak/files/p71.pdf#page=2)

## Eliminating the two nonconstant series

The second-difference identity and the first two $m_j$ give

~~~math
 (1-z)^2G=1-2z-zV,\qquad f=(1+V/z)/(1-2z-zV).
~~~

For $V=0$ this is exactly the dyadic limit. For the other two options use the following unreduced data:

~~~math
\begin{array}{c|c|c|c}
 V&A&Q& Q+z^2 A\\ \hline
 s z^k &1+s z^{k-1}&1-2z-s z^{k+1}&(1-z)^2
 \\ s z^k/(1-s z^k)&1-s z^k+s z^{k-1}
   &1-2z-s z^k+s z^{k+1}&(1-z)^2(1-s z^k).
\end{array}
~~~

The circle differences $|Q|^2-|A|^2$ are respectively $|(1-z)(1+s z^k)|^2$ and $|(1-z)(1-s z^k)|^2$. Common factors of $A,Q$ divide the last column and hence are cyclotomic. In lowest terms write $A_0,Q_0$ with $Q_0(0)=1$. For data giving an admissible derived function, Boyd's width equals one. His formula is $\theta^2\exp\int\log(1-|A_0/Q_0|^2)$ with circle probability measure. Jensen gives $\int\log|Q_0|=\log\theta$ since $Q_0(0)=1$ and it has exactly one disk zero $1/\theta$. All factors in the circle differences and the removed common factors have log measure zero. [Boyd's width formula and Lemmas 1–2](https://doi.org/10.1090/S0025-5718-1978-0491587-8)

Put $d=\deg Q_0$, $F=z^dQ_0(1/z)$ and $A_0^\dagger=z^d A_0(1/z)$. For both rows $\deg A_0\le d$ whenever the row is admissible. Boyd's width-one result says that in a sufficiently long prefix of this limit, all differing terminal continuations are the two signs of

~~~math
              f_j=(A_0+e z^j F)/(Q_0+e z^j A_0^\dagger),
                       \qquad e\in\{-1,1\}.
~~~

One can see the identification from the first differing coefficient: the numerator of the difference with $A_0/Q_0$ is $e z^j(FQ_0-A_0 A_0^\dagger)$. Its first nonzero coefficient has absolute value one by the circle identities (including after cancellation). For large $j$ these quotients have a positive simple disk pole by Rouché and convergence near $1/\theta$. They have reciprocal numerator and denominator up to sign, constant term $A_0(0)\ge1$, and realize both unit deviations. Boyd's uniqueness at the first deviation identifies the continuations.

Write $C=Q_0+z^2 A_0$. It is cyclotomic up to sign by the table. The numerator of $1+z^2 f_j$, before any cancellation, is

~~~math
                    C+e z^{j+d+2} C(1/z).
~~~

Reciprocity of $C$ makes this a product of $C$ and a binomial $1\pm z^h$. Thus neither width-one limit can be approached by hard-sign outputs with an exterior root. Every convergent subsequence of a degenerating sequence now has the same dyadic limit, whose pole is $1/2$. This proves localization, including convergence of the seeds by the pole convergence in Boyd's compactness theorem.

## An effective cutoff for each specified prefix

Traverse Boyd's integer coefficient tree with seed bound four. Use the extremal-root tests of Boyd's §3 for the bound on the seed pole. The elementary Parseval inequality $|u_j|\le 4(|u_{j-1}|+1)$ ensures finite branching for the normalization $f=\sum u_jz^j$. Exclude the dyadic cylinder once its first $N$ digits match. Stop each terminal branch, and stop a node as soon as any computable Toeplitz matrix built from its prefix at $c=2$ has a negative principal minor. Also stop the certified width-one cylinders of the two rows above with $k\le N$. Indeed their first differing digit from the dyadic limit is at $k-1$, by the formula for $f$ in terms of $V$. Degenerate rows that do not define a derived function can be discarded by exact disk-root counts, positivity of the pole and the circle identities. Reciprocal quadratic seeds omitted by the tree contribute only their own exterior root.

The width-one cylinders can be found effectively. On each corresponding rational stream find a level with Boyd's interval width below $9/4$, ensuring unique continuations for each first departure after that level. Increase the level to allow both explicit $f_j$ above. The pole of their denominators is positive for all sufficiently large $j$ by checking opposite signs at two rational endpoints around the limiting positive simple zero of $Q_0$, with an explicit bound on the decaying error. On a smaller isolating interval the limiting numerator is bounded away from zero by coprimality, so the same estimate excludes cancellation there. The identity of the shifted numerators then discards the entire cylinder. [Boyd's effective first-departure test, Lemma 2](https://doi.org/10.1090/S0025-5718-1978-0491587-8)

This tree terminates. Otherwise finite branching supplies an infinite path. Boyd's description of infinite paths puts it in the proper derived class. Its matrices at two are all positive semidefinite, so the measure classification puts it in one of the cylinders that was stopped. This is a contradiction. At each rejected principal minor, the determinant is a polynomial in $c$ strictly negative at two. Exact root isolation gives a rational interval to the right of two on which it stays negative. Take the minimum of those finitely many interval lengths and the positive margins of the finitely many genuine terminal outputs. Every surviving hard-sign root outside the omitted dyadic prefix has $\tau+\tau^{-1}$ uniformly above two. The initial bound four covers every potential root with $1<\tau\le 3/2$, as follows from the seed bound above.

Finally, the prefix forces $|P(0)|=1$. When $P(0)=1$ the hard-sign host has value $2P(1)<0$ at one, so it always has an exterior root. When $P(0)=-1$ it vanishes at one and its derivative there is $2P'(1)-(\deg P-2)P(1)$. A negative derivative gives an exterior root by continuity. Conversely, if an exterior root exists, all circle poles of $2G-1$ are simple. Indeed the corrected positive-real function at the exact value $c>2$ has at most simple circle poles by its positive measure representation, and $c-z-z^{-1}$ never vanishes on the circle. As $`P^*(1)\ne0`$, the root at one is simple. The monic host has precisely one simple positive exterior root, so its derivative at one must then be negative. This proves the stated integer criterion. This derivative criterion concerns shift two. The full reciprocal-polynomial problem also includes unrestricted shift one and units with several expanding places.

## A finite prefix forces the hard-sign host to be cyclotomic

Here is a direct proof using the first index at which a real number leaves a small interval about zero. Fix an integer $k\ge900000000000$ and suppose $f$ agrees with $(1-2z)^{-1}$ through degree $k-2$. We will exclude every hard-sign exterior root. Put $\eta=c-2>0$ and $b_j=2m_j-m_{j-1}-m_{j+1}$ for the even extension of the integers $m_j$. Then $v_j=b_j+\eta m_j$ and $b_0=2$. On the initial prefix $m_j=1-j$ through $j=k$ and $b_j=0$ for $1\le j<k$. The all-ones bound above gives $\eta k^2\le8$. The length-$`k`$ Gram matrix of the characters in the positive measure with Fourier coefficients $v_j$ has operator norm at most 12 by its absolute row sums, using $v_0=2+\eta$ and $v_j=\eta(1-j)$ for $1\le j<k$. Bessel's inequality for any translated block therefore gives

~~~math
           \sum_{h\in I}|v_h|^2\le 12(2+\eta)\le36
           \qquad (I\text{ any }k\text{ consecutive integers}).
~~~

Write $\sigma=1/30000$. An integer symmetric matrix $B$ with diagonal two is positive semidefinite whenever it is entrywise within $\sigma$ of a positive semidefinite matrix. Indeed a minimal nonpositive-semidefinite principal block has order $h\le10$ by the order-ten theorem applied after subtracting $2I$. By interlacing it has just one negative eigenvalue $-e$. It is nonsingular. To see this, if it also had a zero eigenvalue, the coefficient of the lowest nonzero power of $x$ in $\det(xI+B)$ would be negative, since it is the product of the nonzero eigenvalues. It would also be a sum of proper principal minors, all nonnegative. Thus its determinant has absolute value at least one. For $0<e<1$ its other $h-1$ eigenvalues have sum at most $2h+1$. The arithmetic-geometric mean gives $1\le e((2h+1)/(h-1))^{h-1}<2051e$ for $2\le h\le10$. Entrywise perturbation by $\sigma$ changes the eigenvalues of this block by at most $10\sigma<1/2051$. This contradiction proves the claim. [Vijayakumar's order-ten theorem and Jiang's proof, §§1–2](https://arxiv.org/html/2408.16860v2)

Let $j$ be the first index with $|\eta m_j|>\sigma$. It exists because $G$ has a nonremovable pole at $1/\tau<1$, so its Taylor coefficients are unbounded. The prefix ensures $j>k$. The $j$-site integer matrix $`B=(b_{r-s})_{0\le r,s\lt j}`$ uses only lags below $j$, hence it is positive semidefinite by the preceding result applied to $(v_{r-s})$. Take Gram vectors $q_0,\ldots,q_{j-1}$. Put $t_h=1-m_h$. Telescoping the second differences gives

~~~math
        t_h=\tfrac12\left\|\sum_{i=0}^{h-1}q_i\right\|^2
        \quad (0\le h\le j),\qquad
        |\sqrt{t_j}-\sqrt{t_{j-l}}|\le\sqrt l \quad (0\le l\le k).
~~~

The second inequality holds because every block of at most $k$ consecutive Gram vectors is orthogonal and each has squared norm two. In particular $t_j\ge0$, so the first crossing has $\eta t_j>\sigma+\eta$. At the preceding index $\eta t_{j-1}\le\sigma+\eta$. The length-one estimate gives $\sqrt{\eta t_j}\le\sqrt{\sigma+\eta}+\sqrt\eta$. Since $\eta k\le8/k\le\sigma/100$, the last $k$ indices satisfy

~~~math
   0.9\sqrt\sigma\le\sqrt{\eta t_h}\le1.2\sqrt\sigma
           \qquad(j-k+1\le h\le j).
~~~

For the upper bound combine the estimate at $j-1$ with $\sqrt{\eta k}$ and $\sqrt\eta$, using $k\ge100$ and $\eta\le\sigma/10000$. In particular $-2\sigma\le\eta m_h\le-\sigma/2$ on all these sites. Integrality of $b_h$ gives $|v_h|\ge\sigma/2$ on each. Their squared sum is at least $k\sigma^2/4\ge250$, contradicting the bound 36. This rules out the proposed root and proves the coefficient assertion. A smaller explicit cutoff follows by comparing positive Toeplitz forms at two block lengths. [Second proof](a-finite-prefix-cutoff-for-all-pisot-shifts-of-order-two.md)

## Which limits occur at higher shifts

The limiting measure also explains why larger shifts are easier, without enumerating individual seeds. For a fixed shift $n\ge3$ replace $z^2 f$ by $z^n f$ in the positive kernel. Then $m_0=1$ and $m_1=\cdots=m_{n-1}=0$. In particular $v_1=-1$ and the classification permits only $V=-z$ or $V=-z/(1+z)$. The first would give $G=1$ and $f=0$, impossible. The second has $v_2=1$ and gives $z^n f=z^3/(1-z-z^2)$. Its only admissible shift is three, with $f=1/(1-z-z^2)$. This is a width-one function since $|1-z-z^2|^2-1=|1-z^2|^2$ on the circle. Here $Q+z^3 A=(1-z)^2(1+z)$ and the same synchronized reversal proves that every sufficiently close terminal continuation gives only cyclotomic factors. Therefore no fixed shift $n\ge3$ admits outputs tending to one. Unbounded shifts are excluded by the uniform test-point estimate at any fixed $t$ strictly between one and the plastic number. The earlier finite enumeration additionally computes the sharp determinant minimum in this class. [Uniform test point and exact minimum](the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md)

## What the prefix decides for binary sums in a prime cycle

Let $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$ and $`S_j(x)=\{\sum_{i<j}e_i x^i:e_i\in\{0,1\}\}`$ in $\mathbb F_p$. Mark a multiplier when its order is at least $\lceil\log_2 p\rceil$ and $R(x)=0$ for some noncyclotomic irreducible shift-two factor $R$ which divides a nonzero signed word of degree below $a$ in $\mathbb Z[T]$. The shift-two gap therefore gives the following positive exponent. It is also equivalent to the coefficient assertion above.

~~~math
  \exists c>0\quad |S_a(x)|\ge e^{ca}
   \quad\text{at every marked multiplier at every sufficiently large prime.}
~~~

Indeed the short signed word gives $d=\deg R<a$ and $M(R)\le\sqrt a$. A signed difference of degree $<a$ vanishing at $x$ has resultant with $R$ divisible by $p$ and of magnitude at most $a^d M(R)^{a-1}<p$, so it vanishes at the exterior root $\tau$ as well. The converse follows from divisibility. All binary equalities agree, giving $|S_a(x)|=|S_a(\tau)|\ge\min(2,\tau)^a$. [Real subset sums and resultant transfer](the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md#consequence-for-sums-of-subsets)

Conversely, an arbitrarily long passing prefix with a nontorsion hard-sign output supplies $\tau$ arbitrarily close to one. For each fixed such $\tau<2$, the reciprocal factor $R$ has inverse conjugate $1/\tau$ and all other conjugates on the unit circle. A nonzero difference of two real binary sums at width $a$ has magnitude at least $(1-\tau^{-1})a^{-(d-2)}$ by its algebraic norm. Their containing interval has length at most $\tau^a/(\tau-1)$. It follows that $\ln |S_a(\tau)|=a\ln\tau+O_\tau(\ln a)$. In particular some two binary words collide for all sufficiently large widths. Choose arbitrarily large primes splitting in the splitting field of $R$ and a residue root $x$. For its order $r$, the nonzero resultant of $R$ with $T^r-1$ gives $p\le2^d\tau^r$ and hence $r\ge\lceil\log_2 p\rceil$ eventually. The native collision makes $x$ a marked multiplier, and its support exponent tends to $\ln\tau$. This defeats every proposed positive exponent when the coefficient assertion fails. [Splitting primes and the finite-field formulation](https://arxiv.org/pdf/1810.13363)

The first possible discrepancy in a sufficiently long prefix with a genuine output is $+1$ or $-1$. The extremal discrepancies of magnitude two give only cyclotomic factors. [First-departure proof and restrictions on later coefficients](the-first-dyadic-coefficient-error-at-shift-two.md)
