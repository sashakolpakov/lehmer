# Cumulative readings of all the changes on one binary word

## A single graph of simultaneous readings

Use the [signed Abel test](a-signed-abel-test-on-one-word-length-per-switch.md#one-ratio-with-no-positive-part) with any fixed choices of ties. Its dyadic minima are $`t_i`$, its polynomials $`G_i`$, and its signed coefficients $`c_i`$. Starting sufficiently late, put

~~~math
      u_i=\left\lfloor\frac{\ln2}{t_i}\right\rfloor,\qquad
                         k_i=u_{i+1}-u_i\ge0 .
~~~

These are integer comparisons. If the minimizing integer in the [prime experiment](a-summable-comparison-on-a-single-prime-cycle.md#two-integer-minima-and-a-doubled-word) at $n=2^i$ is $`A_n(x,2)`$, then $`u_i`$ is the last integer $u$ with $`A_n(x,2)^u\le2^{2n}`$.

For a window $a\le i\le b$, take $`k_i`$ readings from $`G_{i+1}`$, each at a stride $q\ge1$. A reading at stride $q$ splits the **same input word** into the residue classes of positions modulo $q$, compresses each class in its original order and returns the remainders of those words modulo $`G_{i+1}`$. Equivalently it returns the remainder of the whole word polynomial modulo $`G_{i+1}(T^q)`$, by grouping the monomials in that division by residue class.

At each insertion take any positive integer $q$ for which the new polynomial has no nontorsion root in common with the previous polynomials. For instance take the least such $q$. Each previous nontorsion root has distinct powers, hence excludes at most $`\deg G_{i+1}`$ values. The gcd condition is finite since cyclotomic factors of degree at most $d$ have order at most $2d^2$ by $\varphi(l)\ge\sqrt{l/2}$. One can start the list once and use its strides on every subsequent subwindow.

Let $`L=L_{a,b}`$ be the monic lcm of the chosen polynomials, with the empty lcm equal to one. Set

~~~math
      D=\deg L,\qquad m_*=4096(D+1)^4 .
~~~

At any width $m$ let $`B_m`$ be the set of joint readings on ordinary binary words, and write $`rB_m`$ for the sum of $r$ copies. This amounts to allowing digits from zero through $r$. The joint tuple is equivalent to the remainder modulo $L$ by monic division. Define $`r_{a,b}`$ to be the first positive integer $r$ with

~~~math
             \frac{|2rB_{m_*}|}{|rB_{m_*}|}\le 2^{m_*/8}.
~~~

**Theorem.** With absolute bounded error, uniformly over sufficiently late starting indices, ending indices, tie choices and allowed strides,

~~~math
      \boxed{\displaystyle
         \log_2(r_{a,b}+1)=\sum_{i=a}^b c_i+O(1).}                    \tag{1}
~~~

In particular the desired uniform positive exponential rate for ordinary sums at every sufficiently large prime and every multiplier of order at least its bit length is equivalent to the following statement about the binary sets alone.

* There is a sufficiently late $a$ such that $`|B_{m_*}+B_{m_*}|\le 2^{m_*/8}|B_{m_*}|`$ for every $b\ge a$.

If the rate fails, at **each fixed** sufficiently late $a$ one has

~~~math
  \boxed{\displaystyle
   \lim_{b\to\infty}\ \sup_{m\ge1}
    \left|\frac1m\ln\frac{|B_m+B_m|}{|B_m|}-\ln(3/2)\right|=0 .}      \tag{2}
~~~

The supremum includes all intermediate lengths. In particular one can prove the desired bound by finding any fixed shortfall from $\ln(3/2)$ at even one length per window along a subsequence with $b\to\infty$ and $a$ fixed. We have no proof of that shortfall.

## The weighted sum of the measures

Write $`h_i=\ln M(G_i)`$ and $H=\ln M(L)$. Each substitution $T\mapsto T^q$ leaves the measure unchanged. The common roots across copies are torsion, so

~~~math
                     H=\sum_{i=a}^b k_i h_{i+1}.
~~~

From the [kernel bounds (3)](comparing-the-two-directions-of-a-change-of-minimizer.md#the-two-marginal-kernels-and-their-intersection) and [signed error (4)](a-signed-abel-test-on-one-word-length-per-switch.md#a-summable-error-from-the-common-word),

~~~math
      \sum_{i\ge a}|h_i-h_{i+1}|\ll t_a,\qquad
      \sum_{i\ge a}|c_i-(h_i-h_{i+1})/t_i|\ll t_a+2^{-a}.
~~~

Indeed $`0\lt t_i-h_i\ll t_i-t_{i+K}`$ for an absolute $K$. The first bound follows by inserting the two neighboring $t$ values and telescoping. The second follows by the same telescoping on the errors there. Since $`|u_i-\ln(2)/t_i|\le1`$, summation by parts gives

~~~math
   \frac H{\ln2}
      =\sum_{i=a}^b c_i-\frac{h_a}{t_a}
                 +\frac{h_{b+1}}{t_{b+1}}+O(t_a+2^{-a}).              \tag{3}
~~~

The endpoint fractions belong to $[0,1]$. If the rate fails, $H\to\infty$ at every fixed starting index by [signed divergence (1)](a-signed-abel-test-on-one-word-length-per-switch.md#the-signed-tauberian-step). At positive limit the nondecreasing integer sequence $`u_i`$ is eventually constant, so all sufficiently late windows are empty.

There is also an infinite statement. On a fixed infinite tail of these readings, one finite digit alphabet can attain the full log measure in the maximum atom estimate for every finite sublist exactly when the uniform rate holds, by [the simultaneous alphabet theorem (1)](one-alphabet-for-all-finite-lists-of-simultaneous-readings.md#the-cost-of-the-union-of-the-roots) and (3). The following finite estimates give (1)–(2) without requiring any infinite probability law.

## A bound for collisions at every width

For $r\ge1$ put $`\theta(x)=\sum_{l\in\mathbb Z}e^{-x l^2}`$, $`\beta_1=\ln2`$ and $`\beta_r=1/(r(r+1))`$ for $r\ge2$. For two independent uniform words with digits through $r$, let $`C_m(r)`$ be the probability that their joint readings coincide. Then

~~~math
       |rB_m|^{-1}\le C_m(r)
          \le(r+1)^{-m}\theta(\beta_r e^{2H})^{(m-D)_+}.               \tag{4}
~~~

The first inequality is Cauchy–Schwarz. A specified difference $R$ of the two words has probability at most $`(r+1)^{-m}\exp(-\beta_r\|R\|_2^2)`$ with coefficient norm. Indeed at one position the probability relative to the zero difference is $`1-|v|/(r+1)`$ for $`|v|\le r`$. For bits the Gaussian bound is an equality on the permitted differences.

A collision requires $R$ to be a multiple of $L$. Enlarge the Gaussian sum to all integral multiples fitting the width. The case $m\le D$ has only the zero vector. Otherwise orthogonalize $L,TL,\ldots,T^{m-D-1}L$ in increasing degree. Every orthogonal residual is $L$ times a real monic polynomial and has norm at least $M(L)=e^H$ by Jensen and Parseval. Sum the integral coordinates in this basis of shifts in order from the lowest degree, leaving the later coordinates fixed at each step. The corresponding one-dimensional Gaussian sum with a possible translation is bounded by the centered one by Poisson summation. This gives (4), using the [triangular Gaussian comparison](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#separating-common-factors-from-accidental-prime-coincidences).

In particular for each fixed $r$ as $H\to\infty$,

~~~math
     0\le\ln(r+1)-m^{-1}\ln|r B_m|\le
                   \ln\theta(\beta_r e^{2H})=O_r(e^{-\beta_r e^{2H}}).
~~~

Taking $r=1,2$ and using (3) proves (2). The same estimate controls the collision entropy per position under the fair digit law.

## The first small doubling ratio

The preceding bound gives $`r_{a,b}\ge e^H/10`$. Indeed for $1\le r\le e^H/10$ we have $`\beta_{2r}e^{2H}\ge100/6`$. Apply (4) at $2r$ and use $`|rB_m|\le(r+1)^m`$ to obtain

~~~math
    \frac1m\ln\frac{|2rB_m|}{|rB_m|}
          \ge \ln(3/2)-\ln\theta(100/6)>(\ln 2)/8 .
~~~

For the last inequality bound the positive-index tail by a geometric series. This direction works at every width.

Conversely take the positive integer $K$ supplied for $L$ alone by the [support estimate (2)](one-alphabet-for-all-finite-lists-of-simultaneous-readings.md#the-cost-of-the-union-of-the-roots). Thus $K+1\le401 e^H$ and $`\ln|K B_m|\ge m H`$. We show

~~~math
       \ln|2K B_m|\le mH+D\ln(10K)+\frac{D(D+1)}2\ln m .              \tag{5}
~~~

Factor $L$ over the integers. For each monic irreducible factor $P$ of multiplicity $s$ and one root $z$, record $U^{(l)}(z)/l!$ for $0\le l\lt s$. All these values together determine the remainder since equality implies divisibility of the difference by every $P^s$. At a conjugate $z'$ the modulus of the $l$-th value is at most $`2K m^{l+1}\max(1,|z'|)^m`$. The value is an algebraic integer. Two distinct values differ by at least one in modulus at some embedding by the nonzero integer norm. In the real embedding coordinates and the two real coordinates for each complex pair, boxes of side $1/2$ therefore separate the values. At most $`10K m^{l+1}\max(1,|z'|)^m`$ intervals suffice per real coordinate. Multiplication over embeddings and derivative orders gives (5), using $`\sum_P(\deg P)s(s+1)\le D(D+1)`$.

Every copy has a nontorsion root and distinct copies have disjoint nontorsion root sets. Hence $H\le D$ since each copy has log measure below one. At $`m=m_*`$ the error in (5) is at most $`m_*(\ln 2)/8`$, using $\ln(10K)\le9+D$ and $`\ln m_*\le9+4D`$. Thus $`r_{a,b}\le K`$. This and the lower bound prove (1) by (3), including the empty window with $`r_{a,b}=1`$.

For clarity, each of these finite tests through the first qualifying alphabet can be performed on weighted sums in one prime cycle. Take $R=500\cdot3^D$, $`m=m_*`$. The sum of absolute coefficients of $L$ is at most $2^D e^H\le6^D$. Remainders of all words with digits through $2R$ have coefficient size at most $V=2Rm(1+6^D)^m$ by iterated monic reduction. Take a prime exceeding $2V+(D+1)(2R+1)^{2m}$. Distinct remainders have nonzero differences modulo this prime and evaluation at some common residue separates all of them by the polynomial root bound. The weights are the evaluations of $T^j\bmod L$, and the case $L=1$ uses zero weights. These weights generally follow a recurrence of higher order than a geometric progression.
