# An integer decay exponent for repeated subset sums before coverage

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, and $m=Ln$ with $L\ge68$ an integer. Use any $x\in\mathbb F_p^\times$ of order at least $m$. Write

~~~math
          S_j=\left\{\sum_{i=0}^{j-1} b_i x^i:b_i\in\{0,1\}\right\},
          \qquad A=S_m.
~~~

The sum of $q$ copies of $A$ is $qA$. For each integer $q\ge1$ put

~~~math
            b_L(q)=\sup_{p,x:\ qA\ne\mathbb F_p}\frac{|A|}{|qA|},
                     \qquad \sup\varnothing=0 .
~~~

This is nonincreasing in $q$. Each eligible set for $q+1$ is eligible for $q$ and its ratio only decreases. The restriction excludes a large ratio caused simply by reaching the whole group. We also give a version with a finite maximum at each index.

## Two possible rates

Let $d_L$ be the least degree of a nontorsion algebraic unit of Mahler measure strictly below $2^{1/L}$, or infinity if there is none.

**Theorem.** With an absolute $c>0$, as $q\to\infty$,

~~~math
              \boxed{\displaystyle
          \begin{aligned}
             d_L<\infty &\quad\Longrightarrow\quad b_L(q)\asymp_L q^{-d_L},
             \\ d_L=\infty &\quad\Longrightarrow\quad b_L(q)\le e^{-c\sqrt q}.
          \end{aligned}}                                               \tag{1}
~~~

In the first case the lower bound holds at every sufficiently large bit length for each fixed large $q$, at a positive proportion of the primes there. It holds also along every sequence $q=q(n)\to\infty$ with $\ln q=o(n)$. Thus both alternatives remain valid for a finite maximum restricted, for example, to bit length $n=q$ for $q\ge2$. The upper bounds in (1) allow **all** bit lengths simultaneously.

In particular a necessary and sufficient condition for a uniform positive gap is that, for some fixed $L\ge68$, for every positive integer $k$,

~~~math
                         \liminf_{q\to\infty}q^k b_L(q)=0.              \tag{2}
~~~

The test lengths can depend on $k$. A proof of (2) for one $L$ is missing. The result below bounds the degree needed to explain a single large ratio.

## A character from small growth of an arbitrary set

First let $A$ be **any** nonempty subset of $\mathbb F_p$ containing zero and suppose $qA\ne\mathbb F_p$. Write

~~~math
       g=\log_2(|qA|/|A|),\qquad T=1+\lceil g\rceil,\qquad
       J=\left\lfloor\frac{q}{10^4 T^2}\right\rfloor .
~~~

If $J\ge1$, some nonzero $\xi\bmod p$ satisfies

~~~math
            \boxed{\displaystyle
             \|\xi v/p\|_{\mathbb R/\mathbb Z}<1/16
                              \quad\text{for every }v\in JA.}          \tag{3}
~~~

Indeed let $r=100T$. Among the $16T$ successive steps of size $J$ starting at $J$, there is an endpoint $k$ with

~~~math
                 |kA|\le 2^{1/16}|(k-J)A| .
~~~

Otherwise the total growth is greater than $2^T$. Put $B=kA$ and let $\mu,\nu$ be the uniform probability measures on $A,B$. The support of $`\mu*\nu^{*r}`$ is $(1+rk)A$. Since $k\le(16T+1)J$ we have $2(1+rk)\le q$. The support has size at most $(p-1)/2$, since any subset of more than $p/2$ elements added to itself gives the field. Its size is also at most $2^g|A|$.

Write $\widehat\mu(\xi)=\sum_a\mu(a)\exp(2\pi i\xi a/p)$ and likewise for $\nu$. By Cauchy–Schwarz and Parseval, omitting the trivial character,

~~~math
        \sum_{\xi\ne0}|\widehat\mu(\xi)|^2|\widehat\nu(\xi)|^{2r}
           \ge\frac{p}{|(1+rk)A|}-1\ge\frac{p}{2^{g+1}|A|}.
~~~

As $\sum_\xi|\widehat\mu(\xi)|^2=p/|A|$, some nonzero $\xi$ has $|\widehat\nu(\xi)|\ge 2^{-1/200}$. Write $\chi$ for this character and $z$ for the phase of its mean on $B$. Then $\sum_{b\in B}|\chi(b)-z|^2=2|B|(1-|\widehat\nu(\xi)|)$. For every $v\in JA$ both $(k-J)A$ and its translate by $v$ are in $B$. Averaging the squared difference over these pairs gives

~~~math
                  |1-\chi(v)|^2\le 8\,2^{1/16}(1-2^{-1/200})<1/16 .
~~~

This proves (3). In particular, writing $\theta(v)$ for the representative of $\xi v/p$ nearest zero, we have $\theta(v+w)=\theta(v)+\theta(w)$ whenever $v,w,v+w\in JA$, since their discrepancy is integral and has magnitude below one.

## Lifting all relations in a box

Return to the powers and suppose $J\ge8$. Set $a=\lfloor(J+1)/2\rfloor$. For each $1\le j\le m$ let $W_j$ be the rational span of all relations

~~~math
               \sum_{i\lt j} c_i x^i=0\bmod p,\qquad
               c_i\in\mathbb Z,\quad |c_i|\le J.
~~~

Write $k_j=j-\dim W_j$. Every integral vector in $W_j$ is a modular relation. In fact each generating relation equates two sums with coefficients between zero and $J$, hence two sums of $J$ binary readings. All partial sums used in forming one such reading, then adding the readings, stay in $JA$. Thus (3) gives $\sum_i c_i\theta(x^i)=0$ in the reals. The equality holds on the span. Reducing it modulo one and using $\xi\ne0$ proves the assertion. Also $k_j\ge1$ since $\theta(1)\ne0$.

Consider the image $\Gamma$ of $\mathbb Z^j$ in $\mathbb Q^j/W_j$. This is a free abelian group of rank $k_j$. Words with digits from zero to $J$ have equal readings exactly when they have equal images in $\Gamma$. Representatives of the $a^{k_j}$ classes of $\Gamma/a\Gamma$ can be chosen with all digits in $[0,a-1]$ by reducing each coordinate. Add each such representative to $a$ times each distinct binary reading. The images are distinct by first reducing modulo $a\Gamma$ and then using torsion freeness. Their digits are at most $2a-1\le J$, so

~~~math
                 |qA|\ge |J S_j|\ge a^{k_j}|S_j| .                    \tag{4}
~~~

In particular $k_j< n/\log_2 a\le n/2$ for every $j$.

### The last pair of equal codimensions

For $\lceil m/2\rceil\le j<m$ we have $W_j\ne0$ and $W_j+XW_j\subseteq W_{j+1}$ in polynomial notation. The sum has dimension at least $\dim W_j+1$ by highest degrees, so $k_{j+1}\le k_j$. Let $w$ be the last such index with equality. It exists since strict decreases throughout would exhaust the positive codimensions. Put $D=k_w$. The decreases after this pair give $m-w\le D$.

At equality $W_w=F\mathbb Q[X]_{<w-D}$ for a primitive integer polynomial $F$ of degree $D$ with $F(0)\ne0$. For clarity, a nonzero space $W$ with $\dim(W+XW)=\dim W+1$ is spanned by consecutive shifts of a polynomial. If $\dim W>1$, the space of $f\in W$ with $Xf\in W$ has dimension $\dim W-1$, and it and its shift span $W$ by highest degrees. Induct from dimension one. Here short relations can be shifted to either endpoint, so the span uses both endpoints. This fixes the degree and the nonzero constant term.

The integral span property gives $F(x)=0\bmod p$. Since $2^w>p$, a nonzero signed relation belongs to $W_w$. It is divisible by $F$ over the integers by Gauss's lemma. Its extreme nonzero coefficients are units, so $F$ can be taken monic with unit constant term.

### The precise measure cutoff

Let $P$ be any irreducible factor of $F$ vanishing at $x$, and $\beta$ a root of $P$. Put $d=\deg P$, $h=\ln M(\beta)$ and $U_j=S_j(\beta)$ in characteristic zero. All binary equalities at width $w$ lift to $P$, and equality at $P$ implies equality at $x$. Thus $|U_w|=|S_w|$. By (4),

~~~math
       \ln|U_w|\le\ln|qA|-D\ln a
            < n\ln2-D\ln a\le w(\ln2)/68 .
~~~

The [binary inverse theorem (1)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) implies that $\beta$ is nontorsion and $\ln|U_w|\ge wh+0.38d$. Indeed $\beta^i\ne1$ for $1\le i<w$ by the order of $x$. Reduce $\beta$ at arbitrarily large primes split in a normal closure, omitting the finitely many primes dividing the norms of those differences from one. At these primes the support is at most $|U_w|$ and the order at least $w$. The inverse theorem gives nontorsion units of bounded degree and measure at the same residue. Only finitely many minimal polynomials occur by coefficient bounds. One recurring polynomial has resultant with $P$ divisible by infinitely many primes, hence equals $P$. This proves the assertion, including the exclusion of roots of unity.

Now $h<(\ln2)/68<\ln a$ and $m-w\le D$. Also $|A|\le2^{m-w}|S_w|$. Thus (4) gives the finite inverse bound

~~~math
     \boxed{\displaystyle
           mh<\ln p,\qquad
           1\le d\le D\le\frac{g}{\log_2 a-1},
                      \qquad m-w\le D .}                              \tag{5}
~~~

This applies at every prime under the stated order, properness and $J\ge8$ conditions. In particular $d_L=\infty$ forces $J<8$, proving the second line of (1).

## Uniform binary counts at the measure cutoff

We give the quantitative version needed also for [adding positions](an-exact-finite-list-for-adding-positions-instead-of-repeating-the-set.md). Let $\beta$ be any nontorsion algebraic unit of degree $d$ with $h=\ln M(\beta)\le(\ln2)/68$. For its conjugates $\gamma$ set $r_\gamma=|\ln|\gamma||$, with $1/0=\infty$, and

~~~math
                   V_j=e^{jh}\prod_\gamma \min(j,1/r_\gamma).
~~~

Count both members of each complex pair. Write $U_j$ for the binary set in $\mathbb Z[\beta]$. With an absolute constant $C$ we have for $q\ge1$ and $j\ge d$

~~~math
          \boxed{\displaystyle
             (Cd)^{-2d}q^d V_j\le |qU_j|\le C^d q^d V_j
                                    \qquad (j\ge d).}                 \tag{6}
~~~

For the upper bound each embedding has radius at most $C q\max(1,|\gamma|)^j\min(j,1/r_\gamma)$ by geometric summation, since $r_\gamma\le h$ by the unit condition. Different readings are separated by at least one in the maximum of the embedding moduli by the nonzero integer norm of their difference. Pack balls of radius $1/2$, using a plane for each conjugate pair.

### Rounding simultaneously at contracting and expanding conjugates

Consider the real zonotope $Z_j=\sum_{i<j}[-1,1]\beta^i$ in embedding coordinates. We claim that every point of $Z_j/32$ lies within $Cd$ in each embedding of a signed reading. The following choice of radius controls all conjugates at once without a separation bound.

Put $\rho=1-1/(10^4d)$, $R=\rho^{-1/2}$ and

~~~math
        c_\gamma=\begin{cases}
                     \gamma,&|\gamma|\le1,
                     \\ 1/\overline\gamma,&|\gamma|>1,
                   \end{cases}
         \qquad
        F_0(z)=\prod_\gamma\frac{1-\gamma z}{1-\rho c_\gamma z}
                   =\sum_{i\ge0} f_i z^i .
~~~

Its coefficients are real and $f_0=1$. On $|z|=R$ each factor has modulus at most $R\max(1,|\gamma|)$. For $|\gamma|\le1$ use $|1-Ru|\le R|1-u/R|$ for $|u|\le1$. For the other factors there is equality by conjugating after factoring out $-\gamma z$. Parseval gives

~~~math
        \sum_{i\ge1} f_i^2\le e^{2h}\rho^{-d}-1<1/48<67/3200.
~~~

For each $\gamma$ the coefficients $b_i$ of $F_0(z)/(1-\gamma z)$ satisfy a uniform bound. In its product omit the corresponding numerator. All other factors together are bounded by $R^{d-1}e^h$, and the remaining reciprocal denominator has squared mean at most $1/(1-\rho)$ on that circle. Hence

~~~math
         \sum_i |b_i|\le
           \left(\sum_i |b_i|^2 R^{2i}\right)^{1/2}
           \left(\sum_i R^{-2i}\right)^{1/2}
                    \le R^{d-1}e^h/(1-\rho)\ll d.
~~~

Given real inputs $|v_i|\le1/32$ in reverse order, use the [triangular matrix rounding theorem (2)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) on the lower triangular matrix with entries $f_{i-k}$ for $i\ge k$. There are signs $s_i$ with $s_i-v_i=\sum_{k\le i}f_{i-k}u_k$ and $|u_k|\le50$. At any conjugate the error

~~~math
               \sum_{i=0}^{j-1}(s_i-v_i)\gamma^{j-1-i}
                     =\sum_{k=0}^{j-1} b_{j-1-k}u_k
~~~

is $O(d)$. This proves the claim.

### Volume of the real set

The covolume of the power basis in embedding coordinates is at least $2^{-d}$ by the discriminant. Thus $Z_d$ has volume at least one. Take $\lfloor j/d\rfloor$ consecutive blocks of $d$ sites. Apply the [triangular volume inequality (6)](../2026-12-19/a-uniform-cover-by-one-binary-progression-in-every-ideal-quotient.md#volume-growth-by-a-triangular-change-of-coordinates) with the linear operator given by multiplication by $\beta^d$. This gives

~~~math
          \mathop{\mathrm{vol}} Z_j\ge
             \mathop{\mathrm{vol}} Z_d
             \prod_\gamma\sum_{i<\lfloor j/d\rfloor}|\gamma|^{di}
                   \ge \mathop{\mathrm{vol}} Z_d\,(Cd)^{-d} V_j .
~~~

For the last step, in each geometric sum peel off the largest term. Their product is at least $e^{(j-2d)h}$. The remaining sums of decaying powers, including the initial one, are at least a constant times $\min(j,1/r_\gamma)/d$ by summing the first terms up to one decay length. The rounding claim covers $Z_j/32$ by $|U_j|$ boxes of volume at most $(Cd)^d$, since signed readings are a translate of twice the binary readings. This proves the binary lower bound after adjusting $C$. For general $q$ dilate these readings by $\lfloor(q+1)/2\rfloor$ and insert smaller independent digits in the first $d$ positions as in (4). This proves (6).

## The power law up to the last proper sumset

Fix $\beta$ as above and a reduction at a root $x$ modulo $p$. Use power-basis coordinates, so the order $\mathcal O=\mathbb Z[\beta]$ is $\mathbb Z^d$ and the kernel ideal $I$ has covolume $p$. For $m\ge d$ let $Z=Z_m$ in these coordinates. By the volume bound just proved and the geometric embedding radii,

~~~math
     \mathop{\mathrm{vol}}Z\asymp_\beta V_m,\qquad
     |N(y)|\le C_\beta r^d V_m\quad(y\in rZ\cap\mathcal O).
~~~

Here $N$ denotes the field norm. We show, with constants independent of the bit length and number of copies, that

~~~math
         qS_m\ne\mathbb F_p \quad\Longrightarrow\quad
                  |qS_m|\gg_\beta q^d |S_m|.                          \tag{7}
~~~

Put $s=(p/V_m)^{1/d}$. Since nonzero elements of $I$ have norm divisible by $p$, the first successive minimum of $I$ with respect to $Z$ is at least $c_\beta s$. By Minkowski's second theorem the product of all $d$ successive minima is $O_\beta(p/V_m)$, so the last one is $O_\beta(s)$. Rounding in the basis of a sublattice generated by these independent vectors shows that every translate of $I$ meets $C_\beta s Z$.

Let $P$ be the minimal polynomial of $\beta$ and $K$ the sum of the absolute values of its coefficients. For $q\ge 2K+4$, every point of $\mathcal O\cap(q/4)Z$ can be represented with integer digits of magnitude at most $\lfloor q/2\rfloor$. Indeed subtract a power-basis integer representation from a real one with digits of magnitude at most $q/4$. The difference is a real multiple of $P$ of degree less than $m$, by polynomial division in the real power-basis space. Round the coefficients of its multiplier to integers and add the resulting multiple back to the integer representation. The digit errors from the real word are at most $K/2$. These signed readings lie in a translate of $qS_m$ after reduction.

Consequently properness forces $q\ll_\beta s$. For small enough fixed $\eta_\beta>0$ the lattice points of $\mathcal O\cap\eta_\beta q Z$ now reduce injectively by the first minimum bound. They number at least a constant times $`q^d\mathop{\mathrm{vol}} Z`$ for large $q$, since $Z$ contains the power-basis cube and rounding points of $(\eta_\beta q-1)Z$ to nearest integers stays in $\eta_\beta q Z$. Take $\eta_\beta\le1/4$. This proves (7) by the upper bound $|S_m|\le |U_m|\ll_\beta V_m$. Bounded $q$ can be absorbed in the constant.

### Finishing the proof of the two rates

Suppose $d_L<\infty$. To prove the upper bound in (1), we need only consider inputs with $|qA|/|A|\le q^{d_L}$ and $qA$ proper. Then $g\le d_L\log_2 q$, so $J\to\infty$ and $\log_2 a=\log_2 q-O_L(\log\log q)$. By (5), $d_L\le d\le D\le d_L+o(1)$. Integrality forces equality eventually. There are only finitely many such polynomials by the measure and degree bounds. Moreover $q<p$ by the presence of zero and one in $A$, so $m\to\infty$. Apply (7) uniformly on this finite list to obtain the upper bound.

For the reverse bound fix one such polynomial of degree $d_L$. At a positive proportion of the primes at each large bit length it has a root, by the fixed-field prime ideal theorem applied to its normal closure. At every such root and $\ln q=o(n)$ the order is at least $m$ and the counts agree with the characteristic-zero counts. Indeed the nonzero norms of $\beta^i-1$ for $1\le i\le m$ are at most $2^{d_L}e^{mh}$, and nonzero differences of digit readings have absolute norm at most $(mq)^{d_L}e^{mh}$. Both bounds are below $p$ eventually because $Lh<\ln2$. Also $|qA|<p$ by (6), and the same estimate gives $|qA|/|A|\ll_\beta q^{d_L}$. This proves (1).

## The Abelian and Tauberian statements

Form $B_L(z)=\sum_{q\ge1} b_L(q)z^q$ for $|z|<1$ and let $`\mathcal D=z\,d/dz`$. For each integer $k\ge0$,

~~~math
      \boxed{\displaystyle
       \lim_{r\uparrow1}(1-r)\mathcal D^k B_L(r)=0
               \quad\Longleftrightarrow\quad
       \lim_{q\to\infty}q^k b_L(q)=0.}                                \tag{8}
~~~

The Abelian direction follows by splitting off a finite prefix. For the Tauberian direction take $r=e^{-1/N}$. Retaining only indices from $\lceil N/2\rceil$ through $N$ bounds the left expression below by $c_k N^k b_L(N)$, using monotonicity. This implication uses the supremum over all bit lengths.

By (1), if $d_L$ is finite, the first $k$ where the Abel expression fails to vanish is exactly $d_L$. At that index it stays bounded above and away from zero. One derivative earlier,

~~~math
                   \mathcal D^{d_L-1} B_L(r)
                          \asymp_L \ln\frac1{1-r}.
~~~

This follows by comparison with $\sum r^q/q$. In the other case every derivative has a finite limit at one. The same alternatives for these Abel values hold for the series of finite maxima at $n=q$, by (1) directly. Monotonicity of those finite maxima is unnecessary.

Thus even a sequence of arbitrarily large derivative orders for which the normalized Abel expression has zero lower limit at one fixed $L$ would prove the gap. The unresolved estimate is the vanishing at unbounded orders. The two directions in (8) alone cannot supply it.

## When the series of finite maxima is a polynomial

Let $c_L(q)$ be the maximum with $n=q$ in place of the unrestricted supremum, with value zero on an empty set. Put $C_L(z)=\sum_{q\ge2} c_L(q)z^q$. This power series has a sharper dichotomy.

* If $d_L=\infty$, it is a polynomial. Indeed $q\ge256\ln(8Lq)$ eventually for fixed $L$, so [full coverage](an-exact-finite-list-for-adding-positions-instead-of-repeating-the-set.md#full-coverage-with-a-logarithmic-number-of-copies) leaves an empty set.
* If $d_L<\infty$, its radius of convergence is one and $\mathcal D^{d_L-1} C_L(r)\asymp_L\ln(1/(1-r))$ by (1). All lower derivatives are finite at one.

Thus for this particular series, smoothness from the left through **all** orders at one implies eventual vanishing of the coefficients. The unresolved issue is to prove that smoothness for one $L$.

## A bound on the full moments for increasing orders

Each fixed order has an exact finite test. By (1), for any integer $k\ge0$,

~~~math
             \sum_{q\ge1} q^k b_L(q)<\infty
                         \quad\Longleftrightarrow\quad d_L>k+1 .       \tag{9}
~~~

The right side can be checked on monic irreducible nontorsion unit polynomials of degrees $d\le k+1$ with coefficients bounded at position $i$ by $2\binom di$. The cutoff $k+1$ includes the logarithmically divergent case. The same test works for the finite maxima.

There is a quantitative estimate on the full sum without enumerating polynomials. For every $\delta>0$, all sufficiently large $k$ in terms of $\delta$ and an absolute $C$,

~~~math
         \boxed{\displaystyle
         L\ge\left(\frac{4\ln2}{9}+\delta\right)
                     \left(\frac{\ln k}{\ln\ln k}\right)^3
           \quad\Longrightarrow\quad
                    \sum_{q\ge1}q^k b_L(q)\le (Ck)^{2k}.}              \tag{10}
~~~

To see this take $Q=\lceil (10^6 k\ln k)^2\rceil$. The [Dobrowolski bound with Louboutin's constant](https://arxiv.org/pdf/1211.3110#page=2) gives $d_L>10^7 k\ln k$ under this hypothesis on $L$ for large $k$. Indeed the log measures through that degree are at least $(9/4-o(1))(\ln\ln k/\ln k)^3$ by eventual monotonicity of the bound and finiteness at bounded degree and measure.

For $q\le Q$, any proper input with $J\ge8$ would have $d_L\le g\le\sqrt{q/80000}$ by (5), a contradiction. Consequently $b_L(q)\le C_0 e^{-c\sqrt q}$ there, with absolute constants. For $q\ge Q$, suppose $g\le(k+2)\log_2 q$. Then $T\le2(k+2)\log_2 q$, and $J\ge8$ by monotonicity of $q/(\ln q)^2$ in this range. For $Q\le q\le k^4$, (5) now gives $d_L\le g\le4(k+2)\log_2 k$, again impossible. For $q\ge k^4$ we have $\log_2 a-1\ge(\log_2 q)/3$ for all large $k$, since $a\gg q/(k\ln q)^2$ and $\ln k\le(\ln q)/4$. This time (5) gives $d_L\le3(k+2)$. Thus $b_L(q)\le q^{-k-2}$ for $q\ge Q$.

The tail contributes at most $\sum q^{-2}$. Grouping the first part by $j=\lfloor\sqrt q\rfloor$ bounds it by $C_0\sum_{j\ge1}(2j+1)(j+1)^{2k}e^{-cj}\le(Ck)^{2k}$ after adjusting $C$, by comparison with a gamma integral. This proves (10). The remaining difficulty is to keep $L$ bounded for unbounded $k$.
