# Prime divisors of the scores under an exact modular dyadic trace

Let $G_m$ be the minimum of $2^{\deg P}\|P^{[m]}\|_1$ over the minimal polynomials of nontorsion algebraic units, where $P^{[m]}$ raises the roots to the $m$th power with multiplicity. Write $h=\inf_P\ln M(P)$. For any odd prime level cutoff $\ell$, the raw log-score Lambert series $L(q)=\sum_{\ell\nmid m}(\ln G_m)q^m/(1-q^m)$ has dyadic coefficients
~~~math
                A_j=[q^{2^j}]L=\sum_{k=0}^j\ln G_{2^k}.
~~~
The full series, even after adding a constant, cannot be a holomorphic weight-two modular or quasimodular form at **any finite congruence level**. Its dyadic coefficients alone characterize attainment of the infimum by approximation within $O(j+1)$ at odd trivial-character levels. See the prime-power argument below. At level 31 the exact best maximum error in the first four normalized dyadic coefficients is
~~~math
             \inf_{f\in M_2(\Gamma_0(31))}
             \max_{0\le j\le3}2^{-j}|A_j-[q^{2^j}]f|
                    =\frac{\ln(13122/2125)}{41}>0.0444 .                \tag{1}
~~~
For arbitrary nebentype there is an arithmetic restriction. If all dyadic coefficients agree with those of one weight-two holomorphic congruence form at **any fixed odd level**, then all $G_{2^j}$ use a finite set of rational primes, and there is a positive integer $D$, depending only on that level, such that
~~~math
                         e^{Dh}\in\mathbb Z_{\ge2}.                      \tag{2}
~~~
Such exact agreement also forces the height infimum to be unattained. The sparse approximation criterion for a positive gap is a separate implication. [Dyadic local factor and sparse approximation](the-dyadic-local-factor-of-the-unthresholded-score-series.md)

## The four coefficients at level 31

The two-dimensional cuspidal subspace is spanned by the newform and its conjugate with $a_2=\beta$, $\beta^2=\beta+1$. Their unnormalized coefficient vectors at $1,2,4,8$ are $(1,\beta,\beta-1,1-2\beta)$ and its conjugate. The level-31 Eisenstein series adds $(1,3,7,15)$. These span the full space because the modular curve has genus two by the index $32$, two cusps, no elliptic points of order two and two of order three, and the weight-two Eisenstein dimension is one. [Level-31 newform coefficients](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/31/2/a/a/) · [Dimension formulas](https://wstein.org/books/modform/modform/dimension_formulas.html)

The three independent vectors span the hyperplane $-5a_1+6a_2-4a_4+a_8=0$. On the raw series that functional is
~~~math
  -2\ln G_1+3\ln G_2-3\ln G_4+\ln G_8
     =\ln\frac{20^3\,136}{12^2\,36^3}=\ln(2125/13122).
~~~
The four integer minima are certified at their unrestricted widths. After normalization the functional has coefficients $(-5,12,-16,8)$, of absolute sum $41$. The distance of a vector to this hyperplane in maximum norm is exactly its absolute residual divided by $41$: corrections of equal magnitude with the corresponding signs attain equality. This proves (1) independently of the existence of a first drop. [Certified score table](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

## A common integer denominator for the Hecke recurrences

Suppose $f$ is holomorphic of weight two at a congruence subgroup containing $\Gamma(N)$ for odd $N$. If its period at infinity exceeds one, averaging $f(z+b)$ over $0\le b<N$ preserves precisely its integral-exponent coefficients and yields a form on $\Gamma_1(N)$. For width one this averaging already fixes $f$.

There is a common polynomial $Q(T)\in\mathbb Z[T]$ with $Q(0)=1$, depending only on $N$, such that $Q(T)\sum_{j\ge0}[q^{2^j}]f\,T^j$ is a polynomial of degree strictly less than $r=\deg Q$. To see this, decompose into character spaces and primitive cusp and Eisenstein series with their degeneracy maps. The dyadic generating function of a normalized newform has denominator $1-a_2T+2\chi(2)T^2$ and numerator one by the Hecke recurrence. For a primitive Eisenstein pair the two roots of the reversed denominator are $\chi_1(2)$ and $2\chi_2(2)$, by the divisor formula. The exceptional weight-two trivial-character differences of the level-one quasimodular series give the ordinary divisor-sum denominator $(1-T)(1-2T)$. Every dilation $f(dz)$ for $d\mid N$, $d>1$, contributes zero to these positive dyadic coefficients. All local polynomial coefficients are algebraic integers. Taking products with their Galois conjugates gives the stated integral common denominator, for arbitrary complex scalar combinations. One may include $(1-T)(1-2T)$ even when the space is zero. [Hecke recurrence and newform decomposition](https://www.mat.uc.cl/~roberto.villaflor/pdf2/teach/AulasIMPA/Notes_IMFEC.pdf#page=160) · [Eisenstein bases and coefficients](https://wstein.org/books/modform/modform/eisenstein.html)

## Extracting primes from the recurrence

Under exact agreement put $b_j=\ln G_{2^j}$. Multiplication by $1-T$ gives $Q(T)\sum b_jT^j$ of degree at most $r$. Write $Q=1+\sum_{i=1}^r q_iT^i$. At every $j>r$, exponentiating the integer recurrence gives the exact identity
~~~math
              G_{2^j}\prod_{i=1}^r G_{2^{j-i}}^{q_i}=1 .
~~~
No prime outside the prime divisors of $G_1,\ldots,G_{2^r}$ at dyadic indices can occur thereafter, by induction. Let $S$ be this finite set. For each $p\in S$, the generating function of $v_{p,j}=v_p(G_{2^j})$ is $P_p(T)/Q(T)$ for an integer polynomial $P_p$ of degree at most $r$ by taking valuations in the same recurrence. This argument uses unique factorization and works with arbitrary complex coefficients of the modular form.

Each $v_{p,j}$ is nonnegative and $O(2^j)$ by comparison with one fixed polynomial. Consequently the rational function
~~~math
                     (1-t)\frac{P_p(t/2)}{Q(t/2)}
~~~
has a finite nonnegative rational limit $w_p$ at $t=1$ because the growth bound ensures boundedness from the left and hence removability. Write $Q(T)=(1-2T)^s R(T)$ with $s\ge1$ and $R(1/2)\ne0$, using the optional factor above. Then $(1-2T)^{s-1}\mid P_p$ in $\mathbb Z[T]$, by boundedness and Gauss's lemma. The quotient has degree at most $r-s+1$, so an explicit common denominator is
~~~math
                         D=2\left|2^{r-s} R(1/2)\right|.
~~~
Since $2^{-j}\ln G_{2^j}\to h$, Abel averaging and the finite decomposition into prime valuations yield
~~~math
                          h=\sum_{p\in S} w_p\ln p .
~~~
This proves $e^{Dh}$ is a positive integer. Its value exceeds one because exact agreement gives rationality of the dyadic trace and hence $h>0$ by the dyadic local-factor result. Equivalently, in the gapless case the positive coefficients $2^{-j}b_j\to0$ have a rational generating function regular at $t=1$, forcing exponential decay by Pringsheim's theorem, in conflict with their unconditional lower bound. Finally $M(P)$ for a monic unit polynomial is an algebraic unit. Pair complex-conjugate roots outside the unit circle and choose the signs of real roots to express $M(P)$ as a product of algebraic units. If $e^h=M(P)$, then $e^{Dh}$ would be a rational integer which is an algebraic unit and exceeds one, an impossibility. This proves (2) and the nonattainment conclusion.

If equality holds only for all sufficiently large $j$, the same arguments give a recurrence outside a finite prefix and hence finite prime support. The valuation generating functions still have rational numerators, whose degrees can now depend on that prefix. Rationality of the Abel limits, positivity of $h$, and nonattainment still follow, with a common denominator allowed to depend on the onset.

## The accuracy that characterizes attainment

Fix a prime $p\ne\ell$. At every width let $d_m$ be the least degree of a score winner. Write $A_j(p)=[q^{p^j}]L$ and $E_j(p)=h(1+p+\cdots+p^j)$. For every fixed polynomial $P$ of log measure $H$ and degree $d$,
~~~math
       mH+d\ln2\le\ln\bigl(2^d\|P^{[m]}\|_1\bigr)\le mH+2d\ln2 .
~~~
The lower inequality uses $M(P^{[m]})=M(P)^m\le\|P^{[m]}\|_1$. The upper bound follows by multiplying the one-norms of the linear factors. Hence $g_m=\ln G_m$ satisfies $g_m/m\to h$ and
~~~math
 A_j(p)-E_j(p)=\sum_{k=0}^j (g_{p^k}-hp^k)
      \ \ge\ \ln2\sum_{k=0}^j d_{p^k}\ \ge\ 2(j+1)\ln2 .            \tag{3}
~~~
The last inequality uses that all algebraic units of degree one are torsion. In particular $p^{-j}A_j(p)\to hp/(p-1)$ by geometric averaging.

If $h$ is unattained, $d_m\to\infty$. Otherwise infinitely many winning polynomials would have bounded degree and bounded measure by $H\le g_m/m$. There are only finitely many such integral polynomials, by the coefficient bound, so a recurring winner would attain $h$. Thus in this case $(A_j(p)-E_j(p))/(j+1)\to\infty$.

If $h$ is attained, let $D$ be the least degree attaining it. Testing that polynomial gives $g_m-mh\le2D\ln2$, hence $d_m\le2D$. Only finitely many polynomials of these degrees have the bounded measures of winners. Eventually every winner has log measure $h$, since a fixed larger value exceeds $g_m/m$ eventually. Thus
~~~math
  D\ln2\ \le\ \liminf_j\frac{A_j(p)-E_j(p)}{j+1}
       \ \le\ \limsup_j\frac{A_j(p)-E_j(p)}{j+1}\ \le\ 2D\ln2 .       \tag{4}
~~~

### Prime-power coefficients of a fixed modular form

Let $f$ be a fixed holomorphic weight-two form of any finite congruence level $N$. Choose $p\equiv1\pmod N$ with $p\ne\ell$. Alternatively allow an arbitrary good prime $p\ne\ell$ if $f\in M_2(\Gamma_0(N))$ has trivial character. Denote its integral-exponent coefficients by $a_n(f)$. Then
~~~math
 \limsup_{j\to\infty}\frac{|A_j(p)-a_{p^j}(f)|}{j+1}
 \ge
 \begin{cases}
 D\ln2,&h\text{ attained, with minimum degree }D,\\
 +\infty,&h\text{ unattained}.
 \end{cases}                                                        \tag{5}
~~~
To prove this, project to integral exponents by the translation average above if necessary. After decomposition into eigensystems the prime-power coefficients at a good prime are sums of terms with bases $p\zeta$, unit-modulus bases $\xi$, and cuspidal bases $\alpha$ of absolute value $\sqrt p$. Here $\zeta,\xi$ are roots of unity. The first two kinds are bounded periodic functions after removing the respective factors $p^j$ and $1$. The cuspidal local polynomial is $X^2-a_pX+p\chi(p)$. At either permitted choice of $p$ its character factor $\chi(p)$ is one. A root $+\sqrt p$ would therefore force a double root. Coleman and Edixhoven prove that this polynomial has distinct roots for weight-two eigenforms at a good prime. Their Corollary 4.1 also recalls the absolute-value bound. Thus none of the cuspidal bases is $+\sqrt p$. The argument applies to arbitrary complex linear combinations. Nontrivial oldform dilations have zero coefficients at these indices. [Coleman and Edixhoven, Theorem 2.1 and Corollary 4.1](https://websites.math.leidenuniv.nl/edixhoven/public_html_rennes/publications/upss.pdf)

Suppose that the left side of (5) is finite. The limit of $p^{-j}A_j(p)$ forces the periodic coefficient of $p^j$ in $a_{p^j}(f)$ to equal $hp/(p-1)$ on every residue class. Subtract $E_j(p)$, which removes this term. The modulus-one terms stay bounded. If $h$ is unattained, (3) implies that the real part of the resulting modular sequence is eventually positive and grows faster than $j$. Some cuspidal term must survive in this real part. Its rational generating function has radius $1/\sqrt p$ and Pringsheim's theorem forces a singularity at the positive real point $1/\sqrt p$. Taking real parts can only add conjugate bases, so this would require the excluded base $+\sqrt p$. This proves the infinite case of (5). [Pringsheim's theorem, Theorem IV.6](https://ac.cs.princeton.edu/home/AC.pdf)

When $h$ is attained, (4) shows instead that $a_{p^j}(f)-E_j(p)=O(j+1)$. There can be no surviving cuspidal term in this complex sequence. Indeed a nonzero such term would force the rational generating function to have radius $1/\sqrt p$, whereas the linear bound gives radius at least one. Thus the modular remainder is bounded. Its contribution to the scaled limsup vanishes, giving (5) and in fact the same limsup as in (4). These estimates continue to hold on adding a scalar multiple of $E_2$ to $f$, since its prime-power coefficients are $-24(1+p+\cdots+p^j)$.

Taking $p=2$, the form $h(3E_2(3z)-E_2(z))/24$ has dyadic coefficients exactly $E_j(2)$. It follows from (4) and (5) that an $O(j+1)$ unnormalized dyadic approximation by some fixed form of odd level and trivial character exists **if and only if** the infimum is attained. In the first-drop problem the degree-ten benchmark has measure $\tau_0$. If $h=\ln\tau_0$ the displayed form has limsup error divided by $j+1$ at most $20\ln2$. If $h<\ln\tau_0$, the established census through degree 55 implies $D\ge56$ if the infimum is attained. If it is unattained, (5) gives infinite limsup. Thus producing a fixed odd-level trivial-character form with limsup dyadic error divided by $j+1$ strictly below $56\ln2$ would rule out a first drop. These inequalities do not supply that approximation. [Degree comparison and census](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

For the full series, a prime $p\equiv1\pmod N$ different from $\ell$ always exists by Dirichlet's theorem. Then (5) rules out even eventual equality along these prime powers, irrespective of attainment or character. The whole raw series plus any constant therefore fails to be holomorphic modular of weight two at every finite congruence level. The same proof applies to holomorphic quasimodular forms of pure weight two, because such a form is a sum of a modular form and a constant multiple of $E_2$. [Structure of holomorphic quasimodular forms on congruence subgroups](https://doc.sagemath.org/html/en/reference/modfrm/sage/modular/quasimodform/ring.html)

## A single Abel test using the integer scores alone

Set $u_j=2g_{2^j}-g_{2^{j+1}}$ and $B(r)=\sum_{j\ge0}u_jr^j$ for $0<r<1$, assigning $+\infty$ when the nonnegative series diverges. Powering a winner of degree $d_m$ gives $G_{2m}\le2^{-d_m}G_m^2$, by the coefficient one-norm inequality applied to $P^{[m]}(T)P^{[m]}(-T)=\pm P^{[2m]}(T^2)$. Thus $u_j\ge d_{2^j}\ln2$. In the unattained case $u_j\to\infty$. If $B$ has radius less than one the extended value is infinite near one. Otherwise, summing from any fixed $J$ and using $(1-r)\sum_{j\ge J}r^j=r^J$ gives $(1-r)B(r)\to\infty$.

In the attained case put $F_j=g_{2^j}-2^j h$. These numbers are bounded above by $2D\ln2$ and eventually bounded below by $D\ln2$. Since $u_j=2F_j-F_{j+1}$,
~~~math
 (1-r)B(r)=(2-1/r)(1-r)\sum_{j\ge0}F_jr^j+(1-r)F_0/r .
~~~
Every subsequential limit as $r\uparrow1$ belongs to $[D\ln2,2D\ln2]$. The census and the degree-ten competitor now give the exact first-drop criterion
~~~math
 h=\ln\tau_0\quad\Longleftrightarrow\quad
        \liminf_{r\uparrow1}(1-r)
        \sum_{j\ge0}\ln\!\left(\frac{G_{2^j}^{\,2}}{G_{2^{j+1}}}\right)r^j
           <56\ln2 .
~~~
In the benchmark case the limsup is at most $20\ln2$. The series in this test uses the unrestricted integer scores and has no parameter determined by the unknown infimum. Proving the strict upper bound on its Abel means remains open.
