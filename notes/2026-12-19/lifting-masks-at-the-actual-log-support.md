# Lifting masks at the actual log support

At a minimum whose rate changes little on doubling, take **any** reduction of the minimizing unit. We prove that the log number of readings is the smaller of the native log support and the log size of the residue field, up to an error smaller than the two-block excess. At smaller primes this gives a lower bound close to the whole log size of the field. At larger primes it controls the number of native readings inside each modular fiber, simultaneously on all masks.

The proof uses the $\ell_1$ Lewis weights of the powers in a polynomial quotient. They give two contractions between successive widths. A sublattice that stays small under both contractions must either gain rank or give a rational invariant subspace. The latter would produce a forbidden factorization at the minimum.

## Result

Use the [ordinary minimum](the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments) at $n=2^j$, with $S=ns_j$ the minimum log support over nontorsion algebraic units. Take any minimizing unit $\alpha$. Let $P$ be the product, with multiplicities, of the nontorsion factors of the [full gcd](one-representative-per-power-fiber-at-a-binary-minimum.md#statement) at threshold $\ln\sqrt 2$. Put

~~~math
 d=\deg P,\qquad H=\ln M(P),\qquad X=S-nH,\qquad
 R=\mathbb Z[T]/(P).
~~~

Here $M$ denotes Mahler measure. In particular $P$ is monic with unit constant term and $P(\alpha)=0$. Work along any sequence on which

~~~math
                  s_j\longrightarrow0,\qquad
                  s_{j+1}/s_j\longrightarrow1 .
~~~

For an ideal $J$ of $R$ put $L=\ln |R/J|$, allowing infinity. Let $Y_m(J)$ count the readings of width-$`m`$ binary words on the powers of $T$ in $R/J$. For $I\subseteq[0,m)\cap\mathbb Z$ and a residue $y\in R/J$, let $N_I(y)$ count the distinct readings in $R$ of binary words supported on $I$ that reduce to $y$.

**Theorem.** Uniformly for all ideals, all $1\le m\le n$, all such masks and all nonempty fibers,

~~~math
                 \boxed{\ln N_I(y)\le (mH+X-L)_++o(X).}               \tag{1}
~~~

For each fixed $\delta>0$, uniformly over $\delta n\le m\le n$,

~~~math
          \boxed{\ln Y_m(J)=\min\{mH+X,L\}+o(X).}                     \tag{2}
~~~

In particular for **every** prime $p$ and every root $x$ of $P$ modulo $p$, taking evaluation at $x$ gives

~~~math
                    \ln Y_n(x)=\min\{S,\ln p\}+o(X).                 \tag{3}
~~~

There is no exception for the order of $x$. If $x$ is a reduction of $\alpha$, each modular fiber contains at most $\exp((S-\ln p)_++o(X))$ readings at $\alpha$, since evaluation at $\alpha$ factors through $R$. For any fixed $\epsilon>0$ and $\ln p\ge S+\epsilon X$, the upper bound improves to $\exp(Cd)$ with absolute $C$. The same improvement holds for $N_I(y)$ under $L\ge mH+X+\epsilon X$. The proof also gives a finite bound before any asymptotic errors, in (11) below.

These conclusions concern the roots of the common polynomial. They do not assert that arbitrary multipliers in a prime field are reductions of the minimizing units.

## Estimates from the minimum

For a monic integral polynomial $G$ with unit constant term put $g=\deg G$, $h_G=\ln M(G)$ and let $E_G(k)$ denote the log volume of the first $k$ shifts of the coefficient vector minus $kh_G$. These excesses are nonnegative and nondecreasing by Gram–Schmidt and Jensen's inequality. The [two-block bounds (1), (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) give

~~~math
              0\lt X\ll n(s_j-s_{j+1})=o(S),\qquad
                          d\ll X/\ln(1/s_j)=o(X).
~~~

Indeed the loss at the same unit on doubling is at most $2n(s_j-s_{j+1})$. Thus [the remainder estimates (9), (14)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#the-entire-shift-excess-after-removing-the-cyclotomic-factors) apply to the singleton list $`\{1\}`$. With repetitions of roots, put

~~~math
 U_w(P)=\frac12\sum_{P(z)=0}
       \ln^+\!\left(\frac{\min(w,1/|\ln |z||)}{d}\right),
                   \qquad 1/0=\infty .
~~~

We have

~~~math
       X=E_P(n)+U_n(P)+o(X),\qquad
       \ln Y_m(0)=mH+X+o(X)\quad(\delta n\le m\le n).                 \tag{4}
~~~

For a width $w\ge g$, write $V_w(G)$ for the matrix whose columns are the coefficients of $T^i\bmod G$, $0\le i<w$, in increasing powers. Then

~~~math
 \frac12\ln\det(V_w(G)V_w(G)^{\mathsf T})
                     =(w-g)h_G+E_G(w-g).                             \tag{5}
~~~

Indeed its integer kernel has basis the fitting shifts of $G$, which together with the first $g$ coordinate vectors are unimodular. On the orthogonal complement of the kernel, the map to remainders has volume factor equal to the covolume of that kernel, by projecting this basis.

## A metric for the entire word

For $w\ge d$ use the columns $v_i$ of $V_w(P)$. All are nonzero because $T$ is a unit. Use the $\ell_1$ Lewis weights of the matrix with **rows** $v_i^{\mathsf T}$, as in [Cohen and Peng, Definition 2.2 and Corollary 3.4](https://arxiv.org/pdf/1412.0588#page=5). The positive weights $\omega_i$ and matrix $B_w$ satisfy

~~~math
          B_w=\sum_{i\lt w}\frac{v_i v_i^{\mathsf T}}{\omega_i},
             \qquad \omega_i^2=v_i^{\mathsf T} B_w^{-1} v_i .
~~~

Here and below a sum over sites starts at zero. We give all the needed properties. Iterating the positive square roots of the right sides as a map on the weights is a contraction with factor $1/2$ in sup distance on their logarithms. Indeed a change of all inputs by factors between $e^{-a}$ and $e^a$ changes both matrices $B_w,B_w^{-1}$ within those factors in positive semidefinite order. This proves existence and uniqueness. The iteration is increasing in the weights and decreases on the old sites when new columns are added at fixed old weights. Starting from ones on both lists proves that the old weights cannot increase upon adding columns. A common invertible linear transformation of the columns preserves the weights by the defining equations.

Taking a trace gives $\sum_i\omega_i=d$. The matrix with columns $B_w^{-1/2}v_i/\sqrt{\omega_i}$ has orthonormal rows, with squared column norms $\omega_i$. In particular $\omega_i\le1$. Put

~~~math
       \|u\|_w^2=u^{\mathsf T}B_w^{-1}u,\qquad
                              D_w=\tfrac12\ln\det B_w .
~~~

The quotient norm is explicitly

~~~math
        \|u\|_w^2=\min_{V_w(P)c=u}\sum_i\omega_i c_i^2
~~~

over real coefficients, by least squares. A difference of any two binary readings has norm at most $\sqrt d$, even when restricted to an arbitrary mask.

Let $A$ be multiplication by $T$ in the power basis of $R$. It is unimodular. Both $V_w(P)$ and $A V_w(P)$ occur as consecutive sublists at width $w+1$. Therefore

~~~math
                  \|u\|_{w+1}\le\|u\|_w,\qquad
                  \|Au\|_{w+1}\le\|u\|_w .                           \tag{6}
~~~

This comparison uses the newly computed weights at each width.

We need the following upper bound, uniformly for $d\le w\le n+d$,

~~~math
                  D_w\le (w-d)H+X+o(X).                              \tag{7}
~~~

To see this, let $\mathcal Z_w=V_w(P)[-1/2,1/2]^w$. In the images $b_i=B_w^{-1/2}v_i$, one has $`\|b_i\|_2=\omega_i`$. For any $d$ columns indexed by $K$, Hadamard gives $|\det b_K|\le\prod_{i\in K}\omega_i$. By the zonotope volume formula and Cauchy–Binet,

~~~math
       e^{-D_w}\mathop{\mathrm{vol}}\mathcal Z_w
            =\sum_K|\det b_K|
            \ge\sum_K\frac{(\det b_K)^2}{\prod_{i\in K}\omega_i}
            =1 .
~~~

By (5) the log volume of $\mathcal Z_w$ is $(w-d)H+E_P(w-d)$ plus the log volume of the orthogonal projection of the cube off the fitting shifts of $P$. By [the ordinary volume bound (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) this last term is at most

~~~math
                U_w(P)+O\big(d(1+H+\ln(1+E_P(w-d)/d))\big).
~~~

Since $w-d\le n$, $E_P(w-d)\le E_P(n)=O(X)$, and $U_w(P)\le U_n(P)+(d/2)\ln(1+d/n)$. Now $d=o(X)$ and (4) prove (7).

## Excluding a proper invariant subspace

A uniform separation will allow us to vary the lattice threshold. There is an absolute $c_0>0$ such that for every nonconstant proper monic divisor $G$ of $P$ in $\mathbb Z[T]$,

~~~math
                      n h_G+E_G(n)>(1+c_0)S .                        \tag{8}
~~~

To prove this, suppose first that $n h_G+E_G(n)\le(1+c)S$ for a small fixed $c>0$. In particular $E_G(n)\ll S$. By the [angular comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error),

~~~math
             E_G(2n)\le E_G(n)+O\left(g+
                          \frac{E_G(n)+g}{\ln(n/g)}\right)
                         = E_G(n)+o(S)
~~~

uniformly in $G$. The number of binary remainders modulo $G$ at width $2n$ is at least $\exp(2n s_{j+1})$ by evaluation at any root. For an upper bound, add unit cells to the distinct integer remainders. They fit in a translate of twice $V_{2n}(G)[-1/2,1/2]^{2n}$ because its first $g$ columns form the identity. The zonotope volume formula, Cauchy–Binet and (5) bound the log count above by

~~~math
            (2n-g)h_G+E_G(2n-g)+g\ln2
                       +\tfrac12\ln\binom{2n}{g}.
~~~

Here $g\ln(2en/g)=o(S)$. In fact for $u=g/S=o(1/\ln(1/s_j))$ its ratio to $S$ equals $u(\ln(1/s_j)+\ln(2e/u))$. Consequently

~~~math
              2S-o(S)\le 2n h_G+E_G(n)+o(S)
                                    \le n h_G+(1+c)S+o(S).
~~~

This gives $n h_G\ge(1-c)S-o(S)$ and $E_G(n)\le 2cS+o(S)$. For $Q=P/G$, we get $n h_Q\le cS+o(S)$. By [the signed combination inequality (6)](one-representative-per-power-fiber-at-a-binary-minimum.md#averaging-the-cost-over-rotations) applied to the difference of the centered log moduli of $P$ and $G$,

~~~math
                 E_Q(n)\ll E_P(n)+E_G(n)+d\ll cS+o(S).
~~~

Now $Q$ has a nontorsion root. By [ordinary comparison (4)](one-representative-per-power-fiber-at-a-binary-minimum.md#statement), $S\le n h_Q+O(E_Q(n)+d)$, impossible for small enough absolute $c$. This proves (8).

For any such $G$ let $\pi$ denote the real linear map from the $P$ remainder space to the $G$ remainder space, induced by monic division. It maps $\mathbb Z^d$ onto $\mathbb Z^g$. The metric induced on that quotient by $`\|\cdot\|_w`$ has matrix $(\pi B_w\pi^{\mathsf T})^{-1}$. Write $\det_w$ for covolume in the metric at width $w$. The full lattice $\mathbb Z^d$ has covolume $e^{-D_w}$. Taking the ratio by the covolume of its image gives

~~~math
       \ln\det_w(\mathbb Z^d\cap\ker\pi)
                =-D_w+\tfrac12\ln\det(\pi B_w\pi^{\mathsf T}).
~~~

Since $\omega_i\le1$, the matrix inside this determinant dominates $V_w(G)V_w(G)^{\mathsf T}$. At $w=n+d$ the right side is at least $-D_{n+d}+nh_G+E_G(n)$ by (5). Equations (7)–(8) give a lower bound $c_0 S/2$.

Every proper nonzero rational subspace invariant under $A$ is such a kernel, extended to the reals. Indeed the subspace over $\mathbb Q$ is an ideal in $\mathbb Q[T]/(P)$, hence corresponds to a monic divisor of $P$, integral by Gauss's lemma. Every integral lattice spanning that subspace has at least the covolume of the intersection of the subspace with $\mathbb Z^d$. By (6), at every earlier width the covolume is at least as large. Thus for $d\le w\le n+d$,

~~~math
        \ln\det_w K\ge c_0S/2
       \quad\text{if }K\subseteq\mathbb Z^d\text{ spans a nonzero
                             proper invariant subspace}.              \tag{9}
~~~

## Growth of the ranks

Fix the ideal $J$, viewed as a sublattice of $\mathbb Z^d$, and one threshold $0\le t\le c_0 S/(4d)$. Put

~~~math
       F_w(t)=\max_{K\subseteq J}
                   \big(t\mathop{\mathrm{rank}}K-\ln\det_w K\big).
~~~

Include the zero lattice with cost zero. Choose a maximizing $K_w$ of greatest rank. A maximum exists by discreteness in the exterior powers of the lattice with the given metric. It is primitive inside $J$.

Every orthogonal quotient of $K_w$ by a primitive sublattice has determinant at most $e^{rt}$ in rank $r$, by comparison with that sublattice. Every nonzero rank-$`r`$ sublattice of the projection of $J$ off the span of $K_w$ has determinant strictly greater than $e^{rt}$. Indeed lift such a sublattice and adjoin $K_w$, using the rank rule in case of equality.

Both maps in (6) send $J$ into $J$. For either map, project the image of $K_w$ off $K_{w+1}$ in the new metric. A positive-rank image would be a contraction of an orthogonal quotient of $K_w$ and at the same time a sublattice of the new projection of $J$. The two determinant bounds contradict one another. Here the kernel of the projected map on $K_w$ is primitive and spans its real kernel on the old span, since membership in the new span is a rational condition. By primitivity in $J$,

~~~math
                       K_w+A K_w\subseteq K_{w+1}.
~~~

Also $F_w(t)$ is nondecreasing by (6). If $`0<\mathop{\mathrm{rank}}K_w<d`$, the rank must increase at the next step. Otherwise its span would be invariant and (9) would contradict $F_w(t)\ge0$.

Start at $w=\max(m,d)$, where $1\le m\le n$. If $K_w$ is nonzero, the rank must reach $d$ by width $w+d$. This is impossible for an infinite-index ideal. Otherwise the full-rank optimizer is $J$ by primitivity, of determinant $\exp(L-D_{w+d})$ in that metric. Thus in all cases

~~~math
                     F_w(t)\le(D_{w+d}+dt-L)_+.                       \tag{10}
~~~

## Counting a single fiber

Subtract one represented reading from the others in the same fiber on any mask. Distinct remainders yield distinct points in $J$ of norm at most $\sqrt d$ in the width-$`w`$ metric. Use [the Gaussian estimate (4)](guessing-the-block-readings-from-their-total.md#a-gaussian-bound-controlled-by-a-single-threshold) with this metric and Gaussian width $e^{t/2-C}$ for a sufficiently large absolute $C$. Its upper bound is $F_w(t)+O(d\exp(-c e^t))$. Removing the Gaussian weight on the ball costs $O(de^{-t})$ in the logarithm. Combining with (10) yields the finite bound

~~~math
  \boxed{\displaystyle
     \ln N_I(y)\le(D_{w+d}+dt-L)_+ + C_1 d e^{-t},
          \quad w=\max(m,d),\quad 0\le t\le c_0 S/(4d).}               \tag{11}
~~~

By (7), $D_{w+d}\le mH+X+o(X)$ since $(w-m)H\le dH=o(X)$. Take $t=0$ for (1). Apply this to the full mask and subtract from the log remainder count in (4) to get the lower bound in (2). Its upper bound follows from (4) and the size of the quotient. This proves (3) as well.

In fact (11) gives the following sharper conclusions.

* If $L\ge mH+X+\epsilon X$ for fixed $\epsilon>0$, take $t=\epsilon X/(2d)$ to get $\ln N_I(y)\le C_1d\exp(-\epsilon X/(2d))$.
* For any infinite-index ideal take $t=c_0S/(4d)$ to get $\ln N_I(y)\le C_1d\exp(-c_0 S/(4d))$. In particular this holds for the map to $\mathbb Z[\alpha]$.
* If $D_{w+d}+dt<L$ and $t\ge\tfrac12\ln d$ in the allowed range, there is **exact** injectivity on the remainder readings. Otherwise a nonzero difference of norm at most $\sqrt d$ would generate a rank-one competitor of nonnegative value, forcing the greatest-rank optimizer to be nonzero. The full-rank case in the proof of (10) would then give $D_{w+d}+dt\ge L$.

The estimates rule out a loss comparable with $X$ from reduction at the size of the minimizing support. They still allow the native minimum rate itself to decrease to zero.

## One coloring for all quotients

There is a simultaneous version for signed representations. Group $[0,n)$ arbitrarily into groups of $r$ sites, allowing a shorter last group. There is a choice of powers of two $r\to\infty$ sufficiently slowly, independent of the ideal and grouping, with the following property. One coloring, injective on each group, works for **all** ideals $J$ at once. In $R/J$ let $A_a$ be the set of sums from the sites of color $a$ and set

~~~math
             B_J=\bigcap_{a=1}^r(A_a-A_a).
~~~

For $L\le S$ we have, uniformly for any $r$ units $u_1,\ldots,u_r$ of the quotient,

~~~math
     \boxed{\displaystyle
          \ln\left|\bigcap_{i=1}^r u_i B_J\right|\ge L-o(X).}          \tag{12}
~~~

For example every prime and every root in (3) with $\ln p\le S$ admits these signed representations in every color after arbitrary nonzero rescalings. The estimate has small relative error when $\ln p\gg X$.

For $L\ge S$ one still has

~~~math
      \boxed{\displaystyle
        \ln|B_J\cap T^n B_J|
                     \ge\max\{X,2S-L\}-o(X).}                        \tag{13}
~~~

The term $X$ is present even for $J=0$.

To prove both claims use the [coloring estimate (12)](common-signed-returns-after-splitting-every-group-of-sites.md#from-volume-to-ordinary-words-in-a-color) at $\alpha$. First fix $r$. Since $\mathbb Z[\alpha]$ is a quotient of $R$, every color has log support at least $S-o(X)$ in $R$. Now (1) gives

~~~math
                        \ln|A_a|\ge\min(S,L)-o(X).
~~~

For (12) start with the entire finite quotient and intersect successively with a suitable translate of each $u_i A_a$. A largest intersection loses at most $L-\ln|A_a|$ in log size by averaging over the quotient. The differences of the resulting set lie in the indicated intersection.

For (13) let $A$ be the entire width-$`n`$ set in $R/J$. We have

~~~math
              \ln|3A|\le S+o(X),\qquad
              \ln|A+T^n A|\le\min(L,2S-X+o(X)).
~~~

Indeed in $R$ use the unit cells of the integer remainder basis as in (8). For $3A$ they cost a dilation by four at width $n$, and for the second sum a dilation by two at width $2n$. In either case apply (5) and the projected volume upper bound used for (7). Here $U_{2n}(P)\le U_n(P)+(d/2)\ln2$, and $E_P(2n)\le E_P(n)+o(X)$ by the same angular comparison as in (8), since $E_P(n)=O(X)$ and $d=o(X)$. Equation (4) now gives the two bounds.

The largest fiber of addition on $A\times T^n A$ gives at least $`\exp(\max\{X,2S-L\}-o(X))`$ elements of $(A-A)\cap T^n(A-A)$ by subtracting one fixed representation. As in [the shared return argument](common-signed-returns-after-splitting-every-group-of-sites.md#shared-returns-at-a-cut), intersect this set successively with translates of each $A_a$ and $T^n A_a$. Each loss is at most $\ln|3A|-\ln|A_a|=o(X)$. The final differences give (13).

All bounds for each fixed $r$ are uniform in the grouping, minimizing choice, ideal and units, with the coloring selected before the last two choices. Increase $r$ through powers of two by a diagonal choice so the total errors divided by $X$ still tend to zero. This proves the simultaneous assertion. The estimates do not claim that every residue has a representation.
