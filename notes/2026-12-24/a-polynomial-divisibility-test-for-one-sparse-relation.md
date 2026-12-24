# A polynomial divisibility test for one sparse relation

## Exponential growth on the original positions

Let $p$ be an odd prime, $`n=\lceil\log_2 p\rceil`$ and $`x\in\mathbb F_p^\times`$ of order at least $n$. Fix $A,C>0$, $`0<\kappa\le1`$ and a positive integer $K$.

Take nonzero integer polynomials $F,U,V$ of coefficient one-norm at most $K$ each. Require $F(0)V(0)\ne0$. Put $M=\max(\deg F,\deg V)\ge1$. All exponents and all three polynomials may vary. Suppose

~~~math
 \begin{aligned}
        x^w F(x)U(x)+V(x)&=0\pmod p,
        \\ w+\deg F+\deg U&\le An,\qquad \deg V\le An,
        \\ w&\ge\kappa M,\qquad
        j\ge\kappa M\quad\text{whenever }j>0,\ [T^j]V\ne0 .
 \end{aligned}                                                       \tag{1}
~~~

There is no lower gap condition inside $U$ or $F$.

Cancel the ordinary polynomial gcd over $\mathbb Q$, writing $`F_0=F/\gcd(F,V)`$ and $`V_0=V/\gcd(F,V)`$. Let $`m_z(P)`$ denote root multiplicity, zero for a nonroot.

**Theorem.** Each of the following tests suffices on its own.

1. All roots of $`F_0`$ lie in the closed unit disk and at least one is not a root of unity.
2. $`F_0`$ has both $z$ and $1/z$ as roots for some $z$ that is not a root of unity.
3. $\deg U\le Cw$ and for some $z$ that is not zero or a root of unity,

~~~math
                        m_z(F_0)>(1+C)m_{1/z}(V_0).
~~~

   In particular a root of $`F_0`$ whose inverse is absent from $`V_0`$ suffices if that root is not a root of unity.

For some $c=c(A,C,\kappa,K)>0$ one then has

~~~math
 \boxed{\displaystyle
       \left|\sum_{i=0}^{n-1}\{0,x^i\}\right|\ge e^{cn}.}              \tag{2}
~~~

In fact the largest probability of a sum with independent fair bits is at most $e^{-cn}$. Only one relation is used.

For example fix $A>0$ and take $u,v\ge1$ with $1/2\le u/v\le2$, $\max(u,v)\le w$ and $w+u+v\le An$. Each sign in

~~~math
       x^w(2x^u+1)(x^v-2)\ \pm\ (2+x^u)(1-2x^v)=0\pmod p
~~~

forces exponential growth. In test 1 take $F=2T^u+1$. A root cannot kill $2+T^u$. To kill $1-2T^v$ its modulus would require $u=v$, when the signs preclude equality. This includes $u=v$ at every spacing, where the two blocks are reversals up to sign. The [cluster estimate for a fixed polynomial](a-four-site-relation-with-a-nonintegral-middle-ratio.md#a-fixed-polynomial-in-two-separated-groups-of-powers) alone uses a lower bound on the reduced spacing when the top polynomial has an exterior root as well.

For an example with just signed digits, let $w>3u>0$, $w+2u+\deg U\le An$ and $\deg U\le Cw$. Take $U$ with at most $K$ nonzero coefficients, all signs, at positions separated by more than $2u$. Test 3 applies to

~~~math
          x^w(1+x^u-x^{2u})U(x)+1+x^u-x^{3u}=0\pmod p .
~~~

Indeed take $z^u=r=(1+\sqrt5)/2$. Then $V(z)=-r$ and $V(1/z)=3-r$.

## A polynomial small at simultaneous zeros

For fixed relatively prime nonzero rational Laurent polynomials $f,B$ in $k$ variables, for each sufficiently large integer $m$ there exists a nonzero integer polynomial $`J_m`$ satisfying

~~~math
        J_m\in(f,B)^m\ \text{over the rational Laurent ring},
                \qquad \ln\|J_m\|_1=o(m).                            \tag{3}
~~~

The coefficient bound is before specialization.

To see this, clear monomials separately, removing any coordinate factors. If either polynomial becomes constant we can take $`J_m=1`$. Otherwise the resulting polynomials are coprime in the polynomial ring. Make a fixed invertible linear substitution over $\mathbb Q$ so that the coefficient of $`Y_1^{\deg f}`$ in $f$ is a nonzero constant. Take the first column outside the zero set of the highest homogeneous part. By elimination in $`Y_1`$ the polynomial ideal contains a nonzero $`R\in\mathbb Q[Y_2,\ldots,Y_k]`$. If $R$ is constant again take $`J_m=1`$. Otherwise a second substitution among the last $k-1$ variables makes its leading coefficient in $`Y_2`$ a nonzero constant. Clear scalar denominators in $f,R$.

Put $L=m^2$. Apply the substitutions to polynomials of total degree at most $L$ in the original variables. Divide first in $`Y_1`$ by $f^m$, then in $`Y_2`$ by $R^m$, retaining remainders. The resulting rational linear map has at most $O(m^2 L^{k-2})$ output coefficients, since total degree has not increased and the first two degrees are $O(m)$. Its kernel lies in the required ideal after undoing the change.

After a common denominator is cleared every matrix entry has magnitude $\exp(O(L))$ or less. For details, consider division in $y$ by the $`m`$th power of a fixed integral polynomial $D$ of total degree $b$ with leading coefficient $c\ne0$ in degree $b$ in $y$. Write

~~~math
 D=c y^b(1+E(1/y)),\qquad E(0)=0 .
~~~

To divide a monomial, the quotient is the polynomial part of its product with

~~~math
              c^{-m} y^{-bm}\sum_{h=0}^{L}
                       (-1)^h\binom{m+h-1}{h} E(1/y)^h .
~~~

The denominator divides $`|c|^{m+L}`$ and the one-norm after clearing it is at most $\exp(O(L))$ by the binomial bound and fixed coefficients. Multiplication back by $D^m$ preserves this estimate. Two such maps and the initial linear substitutions obey the same bound with different constants.

The number of input coefficients is $\asymp L^k$. Allow each to range from zero to $\lfloor e^{\sqrt m}\rfloor$. The log number of images is $O(m^2L^{k-1})=O(L^k)$ by the entry bound. The log number of inputs is $\gg\sqrt m L^k$. Subtract two different inputs with identical image to obtain (3), since $\sqrt m+O(\ln L)=o(m)$.

## From the prime to independent integer coordinates

Suppose (2) fails in its largest probability version. Along a sequence the negative log largest probability is $o(n)$, and $n\to\infty$ since conditioning on all but one bit bounds the largest probability by $1/2$. The [all-prime transfer](../2026-12-18/two-distinct-four-term-relations-force-exponential-binary-growth.md#transfer-to-the-full-prime-field-word) gives a nontorsion algebraic unit $\xi$ of degree $d=o(n)$ and $H=\ln M(\xi)=o(1)$ reducing to $x$. Then $d\to\infty$ by bounded-degree finiteness. In the number field we have

~~~math
                      \xi^w F(\xi)U(\xi)+V(\xi)=0 .                   \tag{4}
~~~

Indeed any nonzero absolute norm would be divisible by $p$ and have logarithm at most $d\ln(K^2+K)+AnH=o(n)$. Also (4) holds at $\xi^{-1}$ by [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169).

Every term other than the constant in (4) has exponent at least $\kappa M$. At a conjugate of smallest modulus $`r<1`$ this gives $1\le(K^2+K)r^{\kappa M}$. Apply [Dimitrov's house theorem](https://arxiv.org/abs/1912.12545) to $\xi^{-1}$ to see $d\ln(1/r)\ge(\ln 2)/4$. Thus $M=O(d)$. Below we need only

~~~math
                              MH/d=o(1).                              \tag{5}
~~~

Pass to a subsequence fixing the coefficients and numbers of terms of $F,V$. Consider the vector of their positive exponents. By a diagonal subsequence each integral linear relation on the entries holds eventually or fails eventually. The relations holding eventually form a saturated subgroup of the free coefficient group. The quotient is free, of rank $k\ge1$. Lifting a basis by fixed integral vectors and evaluating produces integers $`c_1,\ldots,c_k=O(M)`$ with

~~~math
        F(T)=A(T^{c_1},\ldots,T^{c_k}),\qquad
        V(T)=B(T^{c_1},\ldots,T^{c_k}),
~~~

where $A,B$ are fixed integral Laurent polynomials. The identities hold since a finite basis of the relation subgroup vanishes eventually. Every fixed nonzero integral linear combination of the $`c_j`$ is eventually nonzero.

Put $`y_j=\xi^{c_j}`$. For any fixed finite set of distinct Laurent monomials, their values at $y$ are eventually linearly independent over $\mathbb Q$. After substitution and clearing monomials and coefficients, the powers are distinct and span an interval of length $O(M)$. For two or more terms vanishing would contradict [Dobrowolski's sparse-factor lemma](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3) since the number of terms is bounded and (5) holds. One term is automatically nonzero. This argument allows varying coefficients.

## Two distribution estimates

The absolute logarithmic heights of the $`y_j`$ sum to $O(MH/d)=o(1)$. At the complex embeddings their joint law tends to Haar probability on the unit torus. Indeed the moduli concentrate at one by the height bound. For each fixed nontrivial Laurent character its value is a nonzero power of $\xi$ eventually, hence nontorsion and of height tending to zero. Apply [Bilu's theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=1) to these values and use the Fourier criterion on the torus. Repeated embeddings in the larger field occur with equal multiplicity.

We also need the following finite-place estimate for each fixed primitive integral Laurent polynomial $f$ and fixed rational prime $\ell$. Normalize $\nu(\ell)=1$. With the average over the $d$ embeddings into an algebraic closure of $`\mathbb Q_\ell`$ we have

~~~math
                    \mathbb E\min(1,\nu(f(y)))=o(1).                \tag{6}
~~~

Clear a monomial, harmless since all coordinates are units. A constant is immediate. Suppose instead that at least a fraction $\epsilon>0$ of embeddings have valuation at least $\epsilon$ along a subsequence.

Take a large fixed $L$ and the $N=\binom{L+k}{k}$ monomials of total degree at most $L$. Their independence gives $N$ embeddings with nonzero evaluation determinant $\Delta$, by the nonsingularity of the embedding matrix of a field basis. Take conjugates of $\Delta$ in a common normal closure. Each row embedding is individually uniform as the conjugate varies, by transitivity.

Put $`j=\lfloor c_\epsilon L\rfloor`$ for a sufficiently small fixed $`c_\epsilon>0`$. Replace columns by the polynomials

~~~math
                   Y^a f^j,\qquad |a|\le L-j\deg f,
~~~

completed by ordinary monomials to a basis modulo $\ell$. These columns are independent modulo $\ell$ by primitivity. At most $\epsilon N/2$ completion columns are needed for large $L$. The determinant changes by an $\ell$-adic unit. If $s$ rows have the high valuation, each determinant term uses at least $s-\epsilon N/2$ of those rows on the displayed columns. The mean valuation of $\Delta$ is therefore at least $j\epsilon^2 N/2$.

On the other hand $\Delta$ is an algebraic integer. Averaging its log absolute value over complex embeddings using the original columns gives at most

~~~math
                \ln(N!)+ NL\sum_i \mathrm h(y_i),
~~~

where $\mathrm h$ is absolute logarithmic height. This is at least the mean valuation times $\ln\ell$ by the norm. First let the sequence index tend to infinity for fixed $L$, then choose $L$ sufficiently large. Since $`\ln(N!)=O_k(N\ln L)`$ this is impossible. This proves (6).

## The factor to be tested

Divide $A,B$ by their primitive common Laurent polynomial factor of greatest size, meaning the product of common irreducibles with the minimum multiplicities, ignoring scalar and monomial units. Denote the integral quotients by $`A_1,B_1`$, using Gauss's lemma. Cancel in (4), which is legitimate by the independence just proved, to obtain

~~~math
                     B_1(y)=-\xi^w A_1(y) U(\xi).                    \tag{7}
~~~

For a Laurent polynomial $D$ write $D^\iota(Y)=D(Y^{-1})$, inverting all coordinates. Write $`D_c(T)=D(T^{c_1},\ldots,T^{c_k})`$. Our hypotheses imply, after another subsequence, that there is a **fixed** primitive irreducible Laurent factor $f$ of $`A_1`$ with the following properties.

* In test 1, $`f_c`$ has a nontorsion nonzero root and all its nonzero roots lie in the closed unit disk.
* In test 2, $f$ divides $`A_1^\iota`$ and is coprime to $`B_1^\iota`$.
* In test 3, let $b$ and $a$ denote the multiplicities of $f$ in $`A_1`$ and $`B_1^\iota`$ respectively. Then $b>(1+C)a$.

Here is why specialization gives these statements. Any fixed pair of coprime rational Laurent polynomials eventually have no common nontorsion nonzero root after specialization. Indeed clear monomials and apply [Bombieri, Masser and Zannier as stated in Theorem 2.2 of Amoroso, Sombra and Zannier](https://arxiv.org/pdf/1412.8059#page=4). Such a root would give a nonzero bounded integer relation on the $`c_j`$, contradicting eventual independence for each fixed relation. Apply this to distinct irreducibles of $`A_1,B_1,A_1^\iota,B_1^\iota`$ up to associates. In particular the specialized pair $`(A_1)_c,(B_1)_c`$ has exactly the nontorsion multiplicities of $`F_0,V_0`$. At the witness root $z$ choose the unique contributing formal irreducible $f$ of $`A_1`$, passing to a subsequence to fix this choice. Test 1 now gives the root restriction. In test 2 the specialized inverse forces $`f\mid A_1^\iota`$, and in test 3 both multiplicities at $z$ equal the indicated formal multiplicities times the same positive multiplicity of $`f_c`$ at $z$.

In all three cases $f$ is coprime to $`B_1`$, and its logarithmic Mahler measure $m(f)$, the torus mean of $`\ln|f|`$, is strictly positive. By the [multivariable Kronecker theorem](https://doi.org/10.1016/0022-314X(81)90033-0), a primitive irreducible Laurent polynomial of zero measure is cyclotomic in a monomial up to a Laurent unit. Its specializations here have only torsion nonzero roots since every fixed nontrivial monomial has eventually nonzero exponent. This contradicts the choice of $f$.

## Two auxiliary polynomials and one norm

Take $`J_m`$ from (3) for $`f,B_1`$, at order $m$ or a larger fixed multiple of $m$ specified below. We construct another integer polynomial $`I_m`$ with $`\ln\|I_m\|_1=o(m)`$. For each fixed sufficiently large $m$ form

~~~math
                    L_m=\frac{J_m(y) I_m(y)}{f(y)^m}.
~~~

All evaluations are nonzero eventually. We arrange the following bound at complex embeddings, writing $z=\sigma\xi$ and $`y^\sigma=(z^{c_j})_j`$,

~~~math
                  \ln|\sigma L_m|\le O_m(1+M|\ln|z||).              \tag{8}
~~~

The constants can depend on the fixed formal polynomials. At $`|z|\le1`$ the expression for $`J_m/f^m`$ from (3) uses Laurent coefficients and powers of $`B_1/f`$ through the chosen order, with an extra nonnegative power of $f$ if that order exceeds $m$. By (7), $`|z^w U(z)|\le K`$ and $`A_1/f`$ is Laurent. Each fixed Laurent polynomial has absolute value at most $`\exp(O_m(1+M|\ln|z||))`$ at $y^\sigma$. This gives (8) there for every fixed $`I_m`$.

For $`|z|>1`$ use one of the following constructions.

* If $`f\mid A_1^\iota`$ and $f$ is coprime to $`B_1^\iota`$, take $`I_m`$ from (3) for $`f,B_1^\iota`$. Apply the same argument to $`I_m/f^m`$ using (7) at $\xi^{-1}$, where $`|z^{-w}U(1/z)|\le K`$. This covers test 2 and also the case in test 1 when $f$ is associated to $f^\iota$.
* In the rest of test 1 take $`I_m`$ for $f,f^\iota$, which are coprime. Write $`f_c(T)=T^h P(T)`$ with $P(0)\ne0$ and $`|h|+\deg P=O(M)`$. Since $P$ is real with all roots in the closed unit disk, $`|P(1/z)|\le|P(z)|`$ for $`|z|\ge1`$. Indeed for each root $a$ use $`|1-\bar a z|\le|z-a|`$ and conjugation of the root list. Hence $`|f_c(1/z)/f_c(z)|\le\exp(O(M\ln|z|))`$. The ideal expression for $`I_m/f^m`$ proves (8).
* In test 3 write $`D=B_1^\iota/f^a`$. Choose $\tau$ with $`a<\tau<b/(1+C)`$ and an integer $l\ge1$ so large that

~~~math
                    l\min(1,b-(1+C)\tau,\tau-a)\ge1 .
~~~

  Use order $lm$ for both $`J_m`$ and $`I_m`$, taking $`I_m`$ for $f,D$. Put $`D_z=|f_c(z)|`$ and $`r=|z|>1`$. Up to factors bounded by $`\exp(O_m(1+M\ln r))`$, equation (7) forward and at the inverse gives

~~~math
       |B_1(y^\sigma)|\le D_z^b r^{(1+C)w},\qquad
             |D(y^\sigma)|\le D_z^{-a}r^{-w}.
~~~

  For $`D_z\le r^{-w/\tau}`$ the first bound is at most $`D_z^{b-(1+C)\tau}`$ up to those factors, so the ideal expression for $`J_m`$ supplies a factor $`D_z^m`$. If $`r^{-w/\tau}<D_z<1`$, the second bound is at most $`D_z^{\tau-a}`$ up to the same type of factors, so $`I_m`$ supplies $`D_z^m`$. Use the direct polynomial bound for the other numerator, or for both when $`D_z\ge1`$. This proves (8).

### Finite places

Let $N$ denote the norm in $\mathbb Q(\xi)$. For every fixed $m$,

~~~math
                      d^{-1}\ln|N(L_m)|\ge-o(1).                     \tag{9}
~~~

Indeed (3) and (7) show that $`J_m(y)/f(y)^m`$ is integral up to a fixed integer denominator $`b_m>0`$, since $`B_1(y)/f(y)=-\xi^w(A_1/f)(y)U(\xi)`$. The defining expression for $`L_m`$ gives another bound. Together they give

~~~math
             (-\nu(L_m))_+\le\min(v_\ell(b_m),m\nu(f(y))).
~~~

Apply (6) at the finitely many primes dividing $`b_m`$, multiplying its estimate by $`\max(m,v_\ell(b_m))`$, and use the norm. This proves (9).

### Complex embeddings

For fixed $`0<\delta<1`$ on the embeddings with $`|f(y^\sigma)|\ge\delta`$ use the direct bound

~~~math
     \ln|\sigma L_m|\le\ln\|J_m\|_1+\ln\|I_m\|_1
          -m\ln|f(y^\sigma)|+O_m(M|\ln|z||).
~~~

On the remaining embeddings use (8). The average cost from $`M|\ln|z||`$ is $2MH/d=o(1)$. Since $`\ln\delta<0`$, in the resulting upper bound we may use $`-m\ln\max(\delta,|f|)`$ everywhere, with an additional $`O_m(1)`$ per exceptional embedding.

The limiting proportion of exceptional embeddings is at most the Haar measure of $`|f|\le\delta`$ on the unit torus, by weak convergence. This tends to zero as $\delta\downarrow0$ since the zero set of a nonzero Laurent polynomial has Haar measure zero. For the truncated logarithm use weak convergence from below, first capping it above at a fixed level exceeding its maximum on the unit torus. Thus, taking the sequence limit first and then $\delta\downarrow0$,

~~~math
          \limsup\frac1d\ln|N(L_m)|
           \le\ln\|J_m\|_1+\ln\|I_m\|_1-m\,m(f).
~~~

By (3) this contradicts (9) for sufficiently large fixed $m$. This proves (2).

The lower gap conditions were used only to obtain (5). The proof does not produce the required relation for an arbitrary input.

## No lower gap and an arbitrary dense upper polynomial

Keep the first two lines of (1), with integer $w\ge1$, and the same three tests. Drop the last line of (1) entirely, including the lower bound on $w$ relative to $M$. Keep the one-norm bound $K$ on $F,V$ only. Write

~~~math
    g=\frac1n\ln\left|\sum_{j=0}^{n-1}\{0,x^j\}\right|,\qquad
               L=\ln(2+\|U\|_1).
~~~

For an absolute $`c_0>0`$ and any $R\to\infty$ with

~~~math
       M\le R,\qquad L\le c_0\,\frac{(\ln R)^4}{(\ln\ln R)^3},
~~~

we have

~~~math
               \boxed{\displaystyle
              g\ge (9/4-o(1))\left(\frac{\ln\ln R}{\ln R}\right)^3 .} \tag{10}
~~~

For example one may take $R=n^\theta$ for fixed $`0<\theta<1`$ if $M\le n^\theta$ and $U$ has polynomially bounded coefficients, with no restriction on its number of terms beyond its degree. This improves the leading coefficient at length $n$ by the factor $\theta^{-3}$. More generally, for $M+L\to\infty$,

~~~math
       g\gg \min\left\{
         \left(\frac{\ln\ln(10+M)}{\ln(10+M)}\right)^3,
         \left(\frac{\ln(2+L)}{L}\right)^{3/4}\right\}.              \tag{11}
~~~

Indeed take $\ln R$ to be the larger of $\ln(10+M)$ and a sufficiently large constant times $L^{1/4}\ln^{3/4}(2+L)$. When $M+L$ is bounded the exponential conclusion follows directly from (2) with a smaller fixed $\kappa$.

### Transferring the dense relation

Suppose (10) fails with a fixed positive shortfall in the coefficient. In particular $g\to0$. The [common lift estimate (1)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) at $N=n$ gives a reciprocal nontorsion unit $\xi$ reducing to $x$ with

~~~math
                 H\lt g,\qquad d\ll n g^{4/3}/\ln(1/g).
~~~

Here the quantity $Y$ in that estimate is at most $ng$. Thus $`dL\ll c_0 n`$ with an absolute implied constant, and $d=o(n)$. A nonzero norm in (4) would have logarithm at most $`AnH+d(L+O_K(1))<\ln p`$ on fixing $`c_0`$ sufficiently small. This proves (4). The [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives

~~~math
              d\ge R^{1+\epsilon}                                    \tag{12}
~~~

eventually for some fixed $\epsilon>0$. Indeed if $d\le R^{1+\epsilon}$ then $H\ge(9/4-o(1))(1+\epsilon)^{-3}(\ln\ln R/\ln R)^3$, contradicting the fixed shortfall for sufficiently small $\epsilon$.

Now (5) holds. Repeat the construction through (9), replacing (8) by

~~~math
                \ln|\sigma L_m|\le O_m(1+L+M|\ln|z||).
~~~

This only changes the bounds for $U(z)$ and $U(1/z)$ by a factor at most $e^L$. Notice that the denominator $`b_m`$ in (9) is independent of $U$. To remove the extra $L$ in the embedding average we need a uniform estimate near zero.

### A sublevel estimate on the circle

For any Laurent polynomial with at most $s$ terms and at least one coefficient of modulus at least one, the Haar measure on the unit circle where its modulus is less than $`0<\delta<1`$ is $`O_s(\delta^{a_s})`$ for some $`a_s>0`$. For one term this is immediate. Otherwise let $i$ be an index with large coefficient and take any other index $j$. For a rotation by $h$ turns take the rotated polynomial minus the original times $e^{2\pi i jh}$. This deletes one term. Outside a set of rotations of measure $O(\sqrt\delta)$, the coefficient at $i$ has modulus at least $\sqrt\delta$, since $(i-j)h$ is uniform modulo one. In the intersection of the original sublevel set with its translate back by $h$, the difference has modulus at most $2\delta$. After division by $\sqrt\delta$ use induction. The mean intersection measure is the square of the original measure. Thus one can take $`a_1=1`$ and $`a_s=a_{s-1}/4`$.

For the fixed formal factor $f$ there are therefore $a,b>0$ such that, for all sufficiently large indices and $R^{-b}\le\delta\le1$,

~~~math
       \Pr_\sigma\{|f(y^\sigma)|<\delta\}\ll_f \delta^a+R^{-b}.       \tag{13}
~~~

Here and below the constants can also depend on the fixed exponent coordinates and the shortfall. We give the details of the transfer.

For the conjugates $`z_i`$ of $\xi$ put $`r_i=|\ln|z_i||`$ and take the probability measure $\mu$ averaging the Poisson probabilities at their arguments with radii $`e^{-r_i-1/d}`$. Then

~~~math
               \sum_{h\ge1}\frac{|\widehat\mu(h)|^2}{h}
                                  \ll\frac{\ln d}{d}.               \tag{14}
~~~

Indeed the diagonal terms in the log kernel sum before division by $d^2$ cost $O(d\ln d)$. For the off-diagonal terms write $`a_i=e^{-r_i}z_i/|z_i|`$. Directly,

~~~math
     |1-e^{-2/d}a_i\bar a_j|\ge e^{-1/d}|1-a_i\bar a_j|
          \ge e^{-1/d}\frac{|z_i-z_j|}{\max(1,|z_i|)\max(1,|z_j|)} .
~~~

The last inequality is equality before damping on opposite sides of the circle, and on the same side follows by squaring. Use the nonzero integer discriminant and $`\sum_i\ln^+|z_i|=H`$ to get (14) by the Fourier series of the log kernel.

For a function $\phi$ bounded by one with Lipschitz constant $B\ge1$, (14), Cauchy–Schwarz and Parseval give discrepancy against Haar at most $O(\sqrt{B\ln d/d})$. In fact $`\sum |h||\widehat\phi(h)|^2\ll B`$ by interpolation between $\phi$ and its derivative. Replacing the Poisson probabilities by their centers costs another $O(B\ln d/d)$ in the average. The first absolute angular moment of the Poisson probability of radius $e^{-u}$ for $1/d\le u\le1$ is $O(u\ln(2/u))$ by integrating the bound $O(u/(u^2+\theta^2))$ in radians. Here $`r_i+1/d\le1`$ eventually and their sum is $2H+1$.

The specialization $`f_c`$ on the circle has a fixed bound for its number of terms and coefficient norm, and exponents $O(M)$. A cutoff equal to one for $`|f_c|\le2\delta`$ and zero for $`|f_c|\ge3\delta`$, linear between the levels, has $`B=O_f(M/\delta)`$. Its Haar integral is $`O_f(\delta^a)`$ by the sublevel estimate, since $`f_c`$ is nonzero and integral. Except on a proportion $`O_f(M H/(d\delta))`$ of the conjugates, radial displacement changes $`f_c`$ by at most $\delta$, by restricting to $`M r_i\le c_f\delta`$ with a sufficiently small constant. These bounds prove (13) by (12) on taking $b>0$ small enough.

### Returning to the norm

In the embedding argument use the threshold $`\delta_R=R^{-b}`$. On its exceptional set the additional average cost from the new version of (8) is at most

~~~math
                 O_m((1+L)(R^{-ab}+R^{-b})+MH/d)=o(1).
~~~

On the other embeddings use the direct polynomial bound as before. To pass from a fixed small truncation $\delta$ to $`\delta_R`$, the difference of the averaged logarithms is bounded by

~~~math
         \int_{\delta_R}^{\delta}
           \Pr_\sigma\{|f(y^\sigma)|\lt v\}\,\frac{dv}{v}
                              \ll_f \delta^a+R^{-b}\ln R
~~~

by (13). Sending the sequence index to infinity and then $\delta$ to zero now gives exactly the earlier contradiction with (9). This proves (10). Neither (10) nor the exponential tests establish uniform exponential growth without an additional hypothesis.
