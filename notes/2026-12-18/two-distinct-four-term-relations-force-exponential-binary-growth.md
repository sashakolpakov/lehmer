# Two distinct four-term relations force exponential binary growth

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, and let $x\in\mathbb F_p^\times$ have order at least $n$. Write $Y_n(x)$ for the number of distinct subset sums of $1,x,\ldots,x^{n-1}$. A relation is a nonzero integer polynomial $W$ with $W(x)=0$ modulo $p$. Normalize by removing the initial monomial, dividing by the coefficient gcd and making the constant coefficient positive. We require the normalized polynomial itself to vanish at $x$. Its span is its degree.

**Theorem.** Fix $A>0$ and a positive integer $K$. Suppose that two distinct normalized relations each have at most four nonzero coefficients, largest coefficient magnitude at most $K$, and span at most $An$. Then $Y_n(x)\ge\exp(c_{A,K}n)$ with $c_{A,K}>0$. The same lower bound holds for the reciprocal of the largest atom for independent fair bits. The relations may be found anywhere on the orbit. All their exponents may vary freely. For example, two different normalized weighted pair-sum equalities, with positive weights at most $K$, suffice. The one surviving normalized relation at a sufficiently slow input must have the shape specified below.

## The shape forced by four sites

Suppose such a relation holds at a nontorsion algebraic unit $\alpha$ of degree $d$ and logarithmic Mahler measure $H$ along a sequence with $H\to0$. The unit is eventually reciprocal by Smyth's nonreciprocal gap, so $\alpha^{-1}$ is a conjugate. Let $R$ be the largest modulus of any conjugate. Dimitrov's house bound gives $d\ln R\ge(\ln2)/4$. If there are at least two sites, the top exponent gap is at most $\ln(3K)/\ln R=O_K(d)$ by evaluating at a largest conjugate and comparing the leading term with the rest. The same estimate holds at the bottom by applying it to the reverse relation. For two or three terms this bounds the entire span by $O_K(d)$, contradicting the sparse-factor bound below at small $H$. A monomial cannot vanish. [Smyth's gap](https://doi.org/10.1112/blms/3.2.169) · [Dimitrov's house theorem](https://arxiv.org/abs/1912.12545)

For four terms write the normalized polynomial as $U(T)+T^b V(T)$, where $U,V$ are binomials with nonzero constants. Both degrees are $O_K(d)$ by the two end gaps. Multiplying the equalities at $\alpha$ and $\alpha^{-1}$ shows that $U(T)U(1/T)-V(T)V(1/T)$ vanishes at $\alpha$. After clearing negative powers, this has at most five terms and degree $O_K(d)$. A nonzero polynomial of this type would again force a uniform gap by Dobrowolski's lemma, so the Laurent polynomials are identical. Their top exponents give $\deg U=\deg V=a$, their top coefficients equate the products of the two coefficients of each binomial, and their constant terms equate the sums of squares. Hence the two binomial coefficient pairs agree up to a common sign and a permutation, since their squared sum and squared difference determine the pair up to those operations. In the same-order case the relation factors into two binomials. Any nontorsion unit root of a binomial would have a rational unit as a nonzero power and would be torsion. In the remaining case the normalized relation is

~~~math
 W(T)=Q+sPT^a+\epsilon sPT^b+\epsilon QT^{a+b},
 \qquad 0\lt a\lt b,\quad (P,Q)=1,\quad s,\epsilon\in\{-1,1\},
~~~

where $P,Q$ are positive integers at most $K$. Put $t=sP/Q$. If $|t|\le1$ and $|w|>1$, the identity $|w+t|^2-|1+tw|^2=(1-t^2)(|w|^2-1)$ makes $|(1+tw)/(w+t)|\le1$. Taking $w=z^a$ at the largest conjugate contradicts $|z^b|>1$. Thus $P>Q$. [Earlier classification for coefficient cost at most six](../../research/lehmer-mahler-measure/which-relations-of-cost-six-can-occur-at-a-slow-multiplier.md#factors-of-the-integer-relation)

## A single relation determines two scales

Let $\alpha$ run through a sequence of nontorsion algebraic units with degrees $d$ and $H=\ln M(\alpha)\to0$. Write $R$ for the modulus of a conjugate $z$ of largest modulus, and $h(\gamma)$ for absolute logarithmic Weil height. Suppose $W(\alpha)=0$ with $P,Q\le K$ as above. Uniformly along such a sequence,

~~~math
  |z^a+t|=O_K(e^{-c/H}),\qquad
  a\ln R=\ln(P/Q)+O_K(e^{-c/H}),\qquad
  \frac{bH}{d}=\ln P+o_K(1).
~~~

Indeed Dimitrov's house bound gives $d\ln R\ge(\ln2)/4$. Dobrowolski's sparse-factor lemma for four distinct powers of span $a+b$ gives $e^H\ge1+0.31d/(4!(a+b))$. As $a<b$, these imply $b\ln R\ge c/H$ with an absolute $c>0$ for sufficiently small $H$. [Dimitrov, Theorem 1](https://arxiv.org/abs/1912.12545) · [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3)

Put $w=z^a$. The root equation is $\epsilon z^b=-(1+tw)/(w+t)$. Its denominator cannot vanish since $t^2>1$. Consequently

~~~math
 |w+t|\le R^{-b}|1+tw|
 \le R^{-b}\big(|1-t^2|+|t|\,|w+t|\big).
~~~

Absorbing the last term gives the first two estimates. It also gives $a=O_K(d)$ by the house bound. Thus $\beta=\alpha^a$ is a nontorsion algebraic unit with $h(\beta)=aH/d\to0$.

In the ring of integers of $\mathbb Q(\alpha)$ the principal ideals generated by $Q\beta+sP$ and $Q+sP\beta$ coincide, because their quotient is a signed power of the unit $\alpha$. Their common ideal divides the principal ideal generated by $Q(\beta^2-1)=\beta(Q\beta+sP)-(Q+sP\beta)$. It is prime to $Q$, since any prime ideal dividing $Q$ cannot divide $P$. All three elements are nonzero. We get

~~~math
 0\le \frac{1}{d}\ln|N(Q\beta+sP)|
 \le \frac{1}{d}\ln|N(\beta^2-1)|=o(1),
~~~

where $N$ is the field norm to the rationals. To prove the last equality, Bilu equidistribution sends the orbit measures of the nontorsion $\beta$ to Haar measure on the unit circle. Repetitions from embeddings of the larger field occur with a fixed multiplicity within each orbit. In the log norm average first divide $|w^2-1|$ by $\max(1,|w|)^2$, at a total cost $2h(\beta)$. Truncate the logarithm of the resulting bounded function from below, use equidistribution on this continuous majorant, and then let the truncation level tend to minus infinity. The circle log mean is zero by Jensen's formula, and the norm is a nonzero integer. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=1)

Now the projective height formula for $[Q+sP\beta:Q\beta+sP]$ gives

~~~math
 \frac{bH}{d}
 =\frac{1}{d}\sum_{\sigma}\ln\max(|Q+sP\sigma\beta|,|Q\sigma\beta+sP|)
   -\frac{1}{d}\ln|N(Q\beta+sP)|.
~~~

The continuous function $\ln\big(\max(|Q+sPw|,|Qw+sP|)/\max(1,|w|)\big)$ is bounded, since the two linear forms have no common zero on the projective line. On the unit circle their moduli agree, and the log mean of $|Qw+sP|$ is $\ln P$. The removed archimedean term equals $h(\beta)$ and tends to zero. This proves the third estimate uniformly over the finite list of $t$.

## Two simultaneous poles

Suppose two such witnesses occur along a sequence with $H\to0$. Pass to a subsequence with constant signs and coefficients. First suppose the reduced exponents are bounded and pass to a subsequence with constant values $u_i=a_i/\gcd(a_1,a_2)$. At each chosen largest conjugate set $y=z^{\gcd(a_1,a_2)}$. We have $y^{u_i}\to-t_i$ for each $i$. The moduli of $y$ are bounded, and along a further subsequence $y\to y_0$ with $y_0^{u_i}=-t_i$.

Consider the two rational functions $D_i(Y)=(1+t_iY^{u_i})/(Y^{u_i}+t_i)$. Each has a simple pole at $y_0$, since $y_0\ne0$ and the numerator there is $1-t_i^2\ne0$. Their quotient therefore tends to a finite nonzero number. Since $|D_i(y)|=R^{b_i}$, this gives $(b_1-b_2)\ln R=O(1)$. At the same time $b_i\ln R\to\infty$, so $b_1/b_2\to1$. The height estimates force $P_1=P_2=P$. Since $|y_0|^{u_i}=P/Q_i$, we have $(P/Q_1)^{u_2}=(P/Q_2)^{u_1}$. At any prime divisor of $P$, both denominators are units, so $u_1=u_2=1$. This also gives $Q_1=Q_2$ and equal pole signs. The two original rational expressions coincide. Their equations at $\alpha$ imply $\alpha^{b_1-b_2}=\epsilon_2/\epsilon_1$. Nontorsion forces $b_1=b_2$ and equal signs, contrary to distinctness.

## A polynomial with a high-order zero for unbounded reduced ratios

It remains to exclude a sequence with $\max(u_1,u_2)\to\infty$. Let $q_i=-t_i$ and $\beta_i=\alpha^{a_i}$. Choose a nonzero polynomial $F(X,Y)$ with coefficients in $`\{-1,0,1\}`$, degrees at most $N$ in both variables and a zero of total order at least $m$ at the fixed rational point $(q_1,q_2)$, such that

~~~math
                  \ln\|F\|_1 < m\ln 2.
~~~

To construct it, consider all $2^{(N+1)^2}$ polynomials with binary coefficients in the square of side $N+1$. Expand at $(q_1,q_2)$ and retain the $m(m+1)/2$ Taylor coefficients with total degree below $m$. After multiplication by the common denominator $(Q_1 Q_2)^N$, each is an integer of magnitude at most $(Q_1 Q_2)^N(N+1)^2(1+K)^{2N}$, by the binomial theorem. Thus the logarithm of the number of possible truncated expansions is $O_K(m^2N)$. Take $m=\lfloor N^{1/3}\rfloor$ and $N$ sufficiently large in terms of $K$. Two binary polynomials then have equal truncated expansions. Their nonzero difference has $`\ln\|F\|_1\le 2\ln(N+1)<m\ln 2`$.

For each sufficiently late index $F(T^{a_1},T^{a_2})$ is a nonzero polynomial. Indeed a coincidence between two monomials of bidegrees at most $N$ requires a nonzero multiple of $(u_2,-u_1)$ as their exponent difference. This is impossible when $\max(u_1,u_2)>N$. The specialized polynomial has at most $(N+1)^2$ nonzero coefficients and degree at most $N(a_1+a_2)=O_{K,N}(d)$. Hence $F(\beta_1,\beta_2)\ne0$ eventually, since Dobrowolski's sparse-factor lemma would otherwise bound $H$ below by a fixed positive constant. A constant or monomial specialization would already have nonzero value.

Take the average over complex embeddings $\sigma$ of $\mathbb Q(\alpha)$, write $r=|\sigma\alpha|$, $`b_*=\min(b_1,b_2)`$ and $`V=b_*\ln^+r`$. The single-witness height formula gives

~~~math
                  \mathbb E V=b_*H/d\longrightarrow\min(\ln P_1,\ln P_2)\ge\ln2.
~~~

Also $V\to0$ in probability. In fact $0\le V\le b_1\ln^+r=\ln^+|(1+t_1\sigma\beta_1)/(\sigma\beta_1+t_1)|$. The orbit of $\beta_1$ tends to Haar measure on the unit circle, where this last function is continuous and identically zero. For each fixed $B>0$ we have $\Pr(V>B)\to0$ and $`\mathbb E[V\,\mathbf 1_{V\le B}]\to0`$ by boundedness and convergence in probability.

Take $B$ sufficiently large in terms of $K$. If $V>B$, both root equations, with $w=\sigma\beta_i$, give $|w-q_i|\le C_K e^{-V}\le1$ by the same absorption estimate as at the largest conjugate. The Taylor expansion of $F$ at the rational point therefore gives $|F(\sigma\beta_1,\sigma\beta_2)|\le C_{K,F} e^{-mV}$. At the other embeddings use the global bound

~~~math
 \ln|F(\sigma\beta_1,\sigma\beta_2)|
 \le \ln\|F\|_1+N\ln^+|\sigma\beta_1|+N\ln^+|\sigma\beta_2|.
~~~

The last two terms average to $o(1)$, since both arguments are units of height tending to zero. Averaging over the two classes of embeddings yields

~~~math
 \limsup\frac1d\ln\left|N_{\mathbb Q(\alpha)/\mathbb Q}\big(F(\beta_1,\beta_2)\big)\right|
 \le \ln\|F\|_1-m\min(\ln P_1,\ln P_2)<0 .
~~~

Indeed the constant $\ln C_{K,F}$ is charged only on a set of probability tending to zero, and this set captures the entire limiting average of $V$. The norm on the left is a nonzero integer, a contradiction. This excludes the unbounded reduced ratios.

## Transfer to the full prime-field word

If the claimed lower bound on the reciprocal largest atom fails, there is a sequence with normalized negative log largest atom $g\to0$. Every finite set of primes has positive minimum $g$ at eligible marks, so the primes tend to infinity. The all-prime inverse estimate gives a marked nontorsion algebraic unit $\alpha$ reducing to $x$, with $H\ll g$ and $d\ll ng/\ln(2+1/g)$. The order hypothesis excludes the cyclotomic alternative at small $g$. Each polynomial $W$ has coefficient one-norm at most $4K$. If $W(\alpha)\ne0$, its nonzero integral norm is divisible by $p$ and has logarithmic magnitude at most $d\ln(4K)+AnH=o(n)$. This contradicts $\ln p\sim n\ln2$. Thus both witnesses lift to the same unit. Along a subsequence the reduced exponents are bounded or their maximum tends to infinity. Both possibilities were excluded above. Finally the support size is at least the reciprocal of the largest atom. [All-prime inverse and cyclotomic alternative](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

## Additive energy of bounded integer multiples of powers

There is a criterion using just a count of equal sums. For $m-1\le An$, take the $Km$ labels $(j,i)$ with $1\le j\le K$, $0\le i<m$, representing $jx^i$. Let $E$ be the number of ordered quadruples of labels for which the first two values sum to the last two. If

~~~math
                    E>2(Km)^2+(K^4+8K)m,
~~~

then the original $n$-site fair word has largest atom at most $e^{-c'_{A,K}n}$ for some $c'_{A,K}>0$.

Indeed at sufficiently small normalized negative log largest atom the theorem and its proof give at most one normalized relation on at most four sites with coefficient magnitudes at most $2K$ and span at most $An$. Any such relation has four sites. Count first the equalities which cancel identically as integer polynomials. If at least two sites occur, every site occurs on both sides, so the two labels on the left are a permutation of those on the right. These account for at most $2(Km)^2$ ordered quadruples. Equalities with all labels at one site account for at most $mK^4$ more. For every sufficiently large $p$, each remaining equality must use four distinct sites, since its nonzero collected polynomial has coefficients bounded by $2K<p$ and its normalization is a relation. With four sites the uncollected magnitudes are at most $K$. Restoring the bottom exponent costs at most $m$ choices, restoring the signed common integer coefficient factor costs at most $2K$ choices, and assigning the two positive and two negative terms to their ordered places costs at most four choices. This gives the additional $8Km$. Bounded primes are absorbed by choosing a smaller positive constant.

This estimate applies whenever the two witnesses are present. Producing them, or obtaining uniform growth for the remaining multipliers, stays open.
