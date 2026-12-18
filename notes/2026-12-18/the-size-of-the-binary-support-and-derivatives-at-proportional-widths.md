# The size of the binary support and derivatives at proportional widths

Let $p$ be a prime, $n=\lceil\log_2p\rceil$, and $x\ne0$ modulo $p$. Use independent fair binary coefficients in $U_N=\sum_{i<N}X_i T^i$. Write
~~~math
     S=\ln|\mathop{\mathrm{supp}}U_n(x)|,\qquad
     A=-\ln\max_y\Pr(U_n(x)=y).
~~~
At depth $t\ge1$ use **$`tn`$** binary coefficients and read the remainder of $U_{tn}$ modulo $(T-x)^t$ over $\mathbb F_p$. Write $S_t$ for log support and $H_t$ for Shannon entropy in nats. One can also use the joint reading modulo $(p,T-z)^t$ for an integer lift $z$ of $x$, or any function of that reading, including evaluation at any lift modulo $p^t$.

**Theorem.** Set $a=A/n$ and $L_a=\ln(1/a)$. For $a$ sufficiently small, uniformly over all the powers, primes and depths,
~~~math
 \begin{aligned}
       S_t&\le t^2 S\big(1+O(\ln L_a/L_a)\big),
       \\ H_t&\le t^2 A\big(1+O((1+\ln\ln L_a)/L_a)\big),
       \\ S_t&\le t^2 A\big(1+O(1/t+(1+\ln\ln L_a)/L_a)\big).
 \end{aligned}                                                         \tag{1}
~~~
In particular if the log support per position at depth $t$ is $\sigma$, ordinary log support per position is at least $(1-o(1))\sigma/t$ as $a\to0$. For the ordinary negative log peak the same lower bound follows from the Shannon entropy per position there, or from $\sigma$ if also $t\to\infty$. These estimates use actual finite counts. They require no choice of primes and no condition on the order.

There is a related bound for the number $J(N)$ of strict increases of the determinant minima at width $N$, as defined below. At every sufficiently large prime,
~~~math
          \boxed{\displaystyle a\gg\frac t{J(tn)^2}\qquad(t\ge1).}      \tag{2}
~~~
Thus the finite condition $J(tn)\le C t$ for a given $t$ forces $a\gg_C1/t$. In particular the least $t$ satisfying this condition is at least $c_C/a$ if such a $t$ exists. The matched widths matter here. At width $n$ alone (2) still gives the [quadratic bound](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#counting-strict-increases-at-every-eligible-order). Uniform exponential growth at all multipliers of order at least $n$ remains open.

## An asymptotic for log support

The following part works in any abelian group. Let the list of $n$ steps be the first $n$ images of one element under successive powers of an automorphism, starting with the identity. Write $S,A$ as above for the resulting sum. For its integer relation lattice $\Lambda$ define
~~~math
   B_s=\min_{M\subseteq\Lambda}
                  \big((n-\mathop{\mathrm{rank}}M)s+\ln\det M\big),
   \qquad u=\ln\sqrt2,\qquad B=B_u,\qquad b=B/n.
~~~
Use Euclidean covolume, with $\det 0=1$. Assume $b>0$ sufficiently small. Put
~~~math
                    L=\ln(1/b),\quad v=L/2,\quad
               \eta=(1+\ln\ln L)/L,\quad \xi=(\ln L)/L .
~~~
We prove
~~~math
        \boxed{\displaystyle
               S=B_v+O(B\xi),\qquad A=B+O(B\eta).}                    \tag{3}
~~~
The peak assertion is [the random mask estimate (2)](retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md). The support assertion uses a different threshold. For instance for $n$ repetitions of one step of infinite order, $S=\ln(n+1)$ while $A=\frac12\ln n+O(1)$.

Write $M_s$ for the greatest-rank minimizer and $k_s$ for its codimension in the ambient coordinates. We recall the [projection and activity properties (4)–(7)](retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs). Every rank-$`j`$ orthogonal quotient of $M_s$ has determinant at most $e^{js}$. Every positive rank-$`j`$ sublattice of the projection of $\Lambda$ off $M_s$ has determinant strictly greater than $e^{js}$. These follow by testing a sublattice and by lifting a projected sublattice, respectively. The lattices are primitive in $\Lambda$ and nested as $s$ increases. In fact any isometric image of a minimizing lattice in another relation kernel lies in the chosen minimizer there at a threshold at least as large, since otherwise projection contracts a quotient of too small a determinant.

Put $M=M_u$ and $k=k_u$, and let $\pi$ be orthogonal projection off $M$. Then
~~~math
                  k\ll B/L,\qquad
            \|\pi e_i\|^2\le1-e^{-8b}\le8b\quad(0\le i\lt n).             \tag{4}
~~~
Indeed at threshold $4b$ the initial subinterval of length $\lfloor n/2\rfloor$ has nonzero minimizing lattice because the zero lattice costs more than $B$. The cost on a subinterval is at most the full cost, by intersecting a minimizer with the deletion hyperplanes, each rank loss having quotient length at least one by integrality. The chosen subinterval minimizer uses both ends since otherwise shifting it isometrically within its interval contradicts inclusion in itself. Its translates make every coordinate active in $M_{4b}$. The quotient bound at each coordinate then gives projection length at most $\sqrt{1-e^{-8b}}$ off its span. Inclusion in $M$ proves the second assertion. The projected coordinate lattice has covolume at least $1/\det M$, by completing a basis of the saturation of $M$ in $\mathbb Z^n$. Apply Hadamard to $k$ independent projected vectors for the first assertion.

For a relation lattice $N$ of codimension $j$, the [projected cube bound](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) gives
~~~math
                  S\le\ln\det N+j\ln2+\tfrac12\ln\binom nj .           \tag{5}
~~~
Indeed use Cauchy–Schwarz on the absolute maximal minors of the projection, whose squares sum to one. In particular $S\le B_v+O(B\xi)$ by taking $N=M_v$, since $j\le k\ll B/L$ and
~~~math
           j\ln 2+\tfrac12\ln\binom nj\le jv+O(B\xi).
~~~
This follows by bounding the excess by $\tfrac j2\ln(4\mathrm e B/j)$ for $j>0$.

### Many outputs with prescribed approximate projections

Independently bias each bit arbitrarily in $[1/4,3/4]$. The negative log peak of the resulting endpoint is at least
~~~math
                              B-O(B\eta).                              \tag{6}
~~~
Here are details of the change to [the Fourier proof (9)–(10)](retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#from-a-thinned-lattice-to-the-ordinary-binary-law). For a bias $q$ in this interval the absolute characteristic function at $y$ in turns is
~~~math
      (1-4q(1-q)\sin^2(\pi y))^{1/2}
             \le\exp(-3\|y\|_{\mathbb R/\mathbb Z}^2/2).
~~~
Thus for an integer $r$ large enough its $r$-th power is bounded by the characteristic function of the centered discrete Gaussian with parameter $\sigma^2=3r/(4\pi^2)$ and weights proportional to $e^{-i^2/(2\sigma^2)}$. This follows by Poisson summation, pairing opposite translates about a nearest integer. For each mask $I$ write $\Phi_I$ for the product of the absolute characteristic functions there on the character group of the steps. Write $B_u(I), k_u(I)$ for the cost and codimension on that mask. The cited Gaussian estimate uses only this pointwise majorant with $\sigma^2$ a constant times $r$, so
~~~math
        -\ln\int\Phi_I^r\ge B_u(I)-C k_u(I)-C e^{-cr}B_u(I).
~~~
Color all sites independently and uniformly with $r$ colors. By Hölder, $-\ln\int\Phi_{[0,n)}$ dominates the mean over colors of the left side at the respective color classes. Average over colorings. The expected cost on a class is at least $B-O(B(1+\ln r)/L)$ and its expected codimension is $O(B(1+\ln r)/L)$ by [the deletion estimate and (8)](retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#integrating-the-deletion-estimate). Take $r=\lceil C_0\ln L\rceil$ for $C_0$ sufficiently large and use Fourier inversion to obtain (6).

The possible projected means of these biased digit vectors form a translate of the zonotope $\sum_i[0,\pi e_i/2]$. Its $k$-dimensional volume is at least $(c/\sqrt b)^k$. Indeed write $\Delta_J$ for the maximal minors of the projected columns in orthonormal coordinates. Then $\sum_J\Delta_J^2=1$ while $\max_J|\Delta_J|\le(8b)^{k/2}$ by (4). The volume equals $2^{-k}\sum_J|\Delta_J|$, giving the bound.

For $k>0$ take a maximal set of means at distances greater than $2\sqrt k$ from one another. Balls of that radius cover the zonotope and have volume at most $C^k$, for instance by integrating a centered Gaussian. There are at least $\exp(kv-O(k))$ chosen means. For each one use biases realizing it. The mean squared distance from the projected random digit vector to this mean is at most $k/4$ by the trace of the projection. A ball of radius $\sqrt k$ about the mean thus realizes at least $\exp(B-O(B\eta)-O(1))$ different endpoints by (6).

### Subtracting repetitions in these balls

Put $\Gamma=\pi\Lambda$ and $s=\exp(v)=1/\sqrt b$. Any one endpoint is represented in at most
~~~math
                   \#\{y\in\Gamma:\|y\|\le\sqrt n\}
~~~
of the disjoint smaller balls. Indeed subtract one representative from the others. Their projected differences are distinct and belong to this set. We show that the log of this number is at most
~~~math
                      kv-(B_v-B)+O(B\xi).                             \tag{7}
~~~
To see this, put $D=\pi M_v$, $`j=\mathop{\mathrm{rank}}D=k-k_v`$. Then
~~~math
                 \ln\det D=B_v-B+ku-k_v v.
~~~
Projection off $D$ in $\Gamma$ gives exactly the projection of $\Lambda$ off $M_v$, denoted by $\Gamma'$. Every sublattice of $\Gamma'/s$ has determinant at least one. Also every sublattice of $`sD^*`$ has determinant at least one, by dualizing orthogonal quotients of $D$, which are orthogonal quotients of $M_v$.

For a lattice $C$ write $`\Theta_C(q)=\sum_{z\in C}e^{-\|z\|^2/(2q^2)}`$. At $q=s\sqrt L$ sum Gaussian weights first on the cosets of $D$. The projection has kernel $D$ on $\Gamma$ by primitivity of $M_v$ in $\Lambda$. Translated Gaussian sums are maximal at zero by Poisson summation, so
~~~math
        \Theta_\Gamma(q)\le\Theta_D(q)\Theta_{\Gamma'}(q)
              \le\frac{(Cq)^j}{\det D}(C\sqrt L)^{k-j}.
~~~
In fact the [weakly stable Gaussian estimate (2)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at a fixed width bounds the Gaussian sums on $`sD^*`$ and $\Gamma'/s$ by constants to their ranks. Use Poisson summation on $D$ for the first factor and the fact that $`\Theta_C(q)/q^{\mathop{\mathrm{rank}}C}`$ is nonincreasing for the other. Since $n/(2q^2)=B/(2L)$ and $k\ll B/L$, taking logarithms gives (7).

Counting all the incidences and applying (7) yields $S\ge B_v-O(B\xi)$. Here $k>0$ implies $B\gg L$ by (4), absorbing the constant loss. If $k=0$, then $B_v=B$, and the peak bound already suffices. This proves (3).

## One polynomial at the original width

Return to $x$ in the prime field. We now write $B_s(w)$ for the cost on $w$ consecutive powers of $x$, so $B_s=B_s(n)$. For every $u\le s\le v$ there is a monic integer polynomial $Q$ with
~~~math
   Q(x)=0\bmod p,\qquad D=\deg Q\ll B/L,\qquad
                    Ds+\ln T_Q(n-D)\le B_s+O(B/L).                    \tag{8}
~~~
Here $T_Q(k)$ is the volume of the coefficient vectors of the first $k$ shifts, with $T_Q(0)=1$. All estimates that use small $b$ hold for sufficiently large primes. In fact the nonzero first step implies $A\ge\ln2$.

First $B_s\le B+(s-u)k\ll B$ by (4). The greatest-rank minimizer is nonzero at width $n$. As width increases its two zero paddings lie in the next chosen minimizer. Their joint rank is strictly larger by the highest occupied position. Thus the codimension decreases weakly, starting no higher than $k$. At some $n\le w\le n+k$ successive codimensions agree.

For these widths we have $B_s(w)\le B_s+O(k b)$. Indeed the subinterval minimizer at threshold $4b$ used for (4) can be placed to reach the last site at every width at least $n$. Thus this last site is active at threshold $4b$ at each such width. Deleting it costs at most $4b$ at any threshold $s\ge u$ by [the deletion argument (5)](retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs). To recall the argument without a restriction on the larger threshold, take the cost difference at $s$ before and after deletion. The smaller minimizer embeds into the larger one. Their orthogonal quotient has rank $j\ge1$ and contains the projected lattice from threshold $4b$ of rank $l\ge1$, with determinant at most $e^{4bl}$. Projecting off that image gives a quotient of the larger minimizer with determinant at most $e^{s(j-l)}$. Thus the cost difference is at most
~~~math
                     4bl+s(j-l)-(j-1)s\le4b .
~~~

At the width of equal codimensions the minimizing lattice is saturated in the full integer lattice. Indeed the index in its saturation divides $p$ by primitivity in the kernel and is at most its determinant, less than $p$ since $B_s(w)\ll B=bn$. By the [consecutive shift argument](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) it has as basis the $w-D$ shifts of a primitive $Q$ of degree $D$ equal to the codimension. Both end coefficients are nonzero by the same shift inclusion used in (4). Each orthogonalized shift has norm at least $M(Q)$ by Jensen and Parseval, since it is $Q$ times a monic polynomial. Therefore $\ln M(Q)\ll b$ and both end coefficients have magnitude one. Choose the leading sign positive. Shift volume is nondecreasing since each new shift has a new leading unit. Shortening to $n-D$ proves (8).

## Raising both multiplicity and number of positions

For a nonzero integer polynomial $Q$ of degree $D$ and positive integers $t,k$,
~~~math
                  \boxed{\displaystyle
          \ln T_{Q^t}(tk)\le t^2\big(\ln T_Q(k)+D/2\big).}              \tag{9}
~~~
Use the [finite Toeplitz estimates (6)–(8) and the lower bound after (8)](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial). For clarity their proof at $k$ gives a real number $c$ and a nonnegative energy $\mathcal E$ with
~~~math
                  2\ln T_Q(k)\ge 2kc+\mathcal E-D .
~~~
The corresponding majorant of $\ln |Q|$ on the circle is $`c+V*\rho`$ in the notation there, with $V(y)=-\ln|1-e^{2\pi i y}|$ of mean zero, $\rho$ a density of mass $k$, and $\mathcal E=\sum_{j>0}|\widehat\rho(j)|^2/j$. Applying the finite strong Szegő upper bound with majorant $`t(c+V*\rho)`$ at size **$`tk`$** gives
~~~math
                   2\ln T_{Q^t}(tk)\le2t^2 kc+t^2\mathcal E .
~~~
Compare the two inequalities before removing the Poisson smoothing in that proof, then pass to the limit by uniform convergence of the symbols. This proves (9).

Each of the $t(n-D)$ shifts of $Q^t$ is a relation for all the readings in (1), since $Q\in(p,T-z)$. Formula (5) at the new width and (8)–(9) give
~~~math
  S_t\le t^2(B_s-Ds+O(B/L))+tD\ln 2+\tfrac12\ln\binom{tn}{tD}.
~~~
The last two terms together are at most $tDv+O(tB\xi)$ by $D\ll B/L$. Taking $s=\max(u,v/t)$ absorbs the $tDv$ term by $t^2Ds$. In particular
~~~math
               S_t/t^2\le B_{\max(u,v/t)}+O(B/L+B\xi/t).              \tag{10}
~~~
This intermediate bound interpolates between the two thresholds in (3). Use $B_{\max(u,v/t)}\le B_v$ for the first bound of (1), and $B_{\max(u,v/t)}\le B+vk/t\le B+O(B/t)$ for the third.

For the Shannon bound take $s=u$ in (8). For any relation lattice of codimension $j$, the Shannon entropy of the endpoint is at most its log determinant plus $O(j)$ by [the projected entropy estimate](retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#upper-entropy-estimate). Indeed on projecting the bits off the relations one can add an independent vector uniform on the Voronoi cell of the projected coordinate lattice at zero, of mean square norm at most $j/12$, and use the Gaussian entropy upper bound. The saturation index bounds the number of values at a given projection. Applied to the shifts of $Q^t$, the bound gives
~~~math
               H_t\le t^2 B+O(t^2 B/L).
~~~
A function of a reading cannot increase either entropy or support. By [the general binary comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), $B\le48A$, so small $a$ suffices throughout. Equation (3) gives $B=A(1+O(\eta))$, $L=L_a+O(1)$, proving (1).

## Strict increases at larger widths

Fix $u'=(\ln2)/3$. At width $N$ use the cost
~~~math
        c_N(M)=(N-\mathop{\mathrm{rank}}M)u'+\ln\det M
~~~
on the kernel of reduction modulo $(T-x)^i$ over $\mathbb F_p$, with minimum $C_i(N)$. Let $J(N)$ count the indices $0\le i<N$ such that $C_i(N)<C_{i+1}(N)$. Equivalently these count strict increases of $\exp(6C_i(N))$, the integer minima of the [cycle test](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#counting-strict-increases-at-every-eligible-order). Take $N=tn$. We prove at every index
~~~math
                 C_{i+1}(N)-C_i(N)\ll n\min(1,\sqrt{ta}).             \tag{11}
~~~
The trivial bound is $\ln p$ by intersecting a minimizer with the next kernel, of index at most $p$ in the current one. Hence assume $ta$ sufficiently small. Use (8) at $s=u$, so $D\ll B/L$ and $\ln T_Q(n-D)\ll B$.

Use the [auxiliary width argument (7)](counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#the-largest-increment-at-the-original-width). At some width $N\le w\le2N$ the greatest-rank minimizer $M$ at depth $i$ is zero or consists of the intersection of the kernel with the integer span of $h$ shifts of a primitive polynomial $F$ of degree $w-h$, where $h$ is its rank. This follows by equal successive codimensions as before, keeping the possible index in the saturation. The zero case forces zero increment already at width $N$ by padding. Otherwise put $l=\max(0,h-D)$ and take $R$ to be $Q$ times the restriction of $M$ to the first $l$ shifts of $F$. This is in the next kernel. Its index inside the $l$ shifts of $FQ$ is at most the index of $M$ inside the $h$ shifts of $F$ by restriction before multiplication.

For the original width use the intersection of $R$ with the padded minimizing lattice $A_i$ at width $N$. The sum $A_i+R$ is in the depth-$`i`$ kernel at width $w$. The inequality $\det(A_i\cap R)\det(A_i+R)\le\det A_i\det R$ by orthogonal projection and addition of ranks gives
~~~math
 \begin{aligned}
       C_{i+1}(N)-C_i(N)&\le c_w(R)-c_w(M)
        \\ &\le Du'+\ln T_{FQ}(l)-\ln T_F(h).
 \end{aligned}
~~~
If $l=0$ the resulting bound is at most $Du'$. Otherwise, for every integer $m\ge2$ the [Toeplitz integral and Hölder comparison](simultaneous-recovery-of-all-binary-collision-multiplicities-at-slow-multipliers.md#a-determinant-estimate-independent-of-the-power-removed) gives
~~~math
       \ln T_{FQ}(l)\le (1-2/m)\ln T_F(l)
                +m^{-1}\ln T_{F^2}(l)+m^{-1}\ln T_{Q^m}(l).
~~~
The fixed-width power estimate in the same reference bounds $\ln T_{F^2}(l)\ll n t$, since $\ln T_F(l)\le\ln T_F(h)\le wu'$ and $\deg F\le2N$. Now use
~~~math
                    m=\lceil 4\sqrt{t/a}\rceil .
~~~
Since $ta$ is small, $m(n-D)\ge 2tn$. Thus (9) and monotonicity give $\ln T_{Q^m}(l)\ll m^2B$. We conclude
~~~math
             C_{i+1}(N)-C_i(N)\ll D+nt/m+m B\ll n\sqrt{ta}.
~~~
This proves (11). The total increase is $Nu'$ since $C_0(N)=0$ and the kernel at $i=N$ is $p\mathbb Z^N$. Summing (11) proves (2).

## A finite depth that detects growth in ordinary cyclic groups

There is always a depth at which the test using the actual outputs gives a positive rate. We can use just **one ordinary integer lift** throughout. Suppose now that $n$ is sufficiently large and the order of $x$ is at least $n$. Write $h_m$ for the least log Mahler measure of a nontorsion unit of degree at most $m$. Choose $y$ uniformly among the residues modulo $p^n$ reducing to $x$. Let $a_t(y)$ be minus the log of the largest probability of $U_{tn}(y)\bmod p^t$, divided by $tn$.

With probability $1-O(n^4\ln n/p)$ over this choice, simultaneously for $1\le t\le n$,
~~~math
       \boxed{\displaystyle
              a_t(y)\gg\min\{1,t h_{tn},t/\ln n\}.}                    \tag{12}
~~~
More precisely, on this same set of lifts
~~~math
      a_t(y)\ge(1-o(1))t h_{tn}
           \quad\text{if}\quad
                  a_t(y)(1+(\ln n)/t)\longrightarrow0.               \tag{13}
~~~
In particular for a sufficiently small absolute $\sigma>0$, let $T$ be the first $1\le t\le n$ for which the median over lifts of the **log support** of $U_{tn}(y)\bmod p^t$ is at least $\sigma nt$. Then
~~~math
       \frac c a\le T\ll\max\{\ln n,1/h_{n^2}\}
                    \ll(\ln n/\ln\ln n)^3 ,\qquad
       aT\ge(1-o(1))\sigma\quad\text{as }a\to0.                         \tag{14}
~~~
Indeed take $t=\lceil\max(\ln n,1/h_{n^2})\rceil$ for the upper bound, using the [degree lower bound](the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md#location-of-the-crossing). For the lower bound use (1) with any lift attaining the threshold. When $a\to0$ the third line of (1) forces $T\to\infty$, after which its relative error tends to zero. If $a$ is bounded below, $T\ge1$ suffices for the first inequality.

We prove (12)–(13). The argument has two parts. Inside the residue class $x$, we control the contribution of the later digits of the lift by comparing **two polynomials** via their resultant. We then control the contribution of the first digit by a discriminant estimate.

### Choosing the later digits simultaneously for many polynomials

Fix $1\le t\le n$ and put $N=tn$. Work with the valuation $v_p$ on an algebraic closure of $\mathbb Q_p$, normalized by $v_p(p)=1$. For $0<\epsilon\le1$ use the finite family of monic integer polynomials $F$ with unit constant coefficient, degree below $N$ and $\ln T_F(4N)\le5\epsilon N$. The family includes one and is finite by the measure bound from Jensen and the elementary symmetric formulas.

For any two members $F,G$ put $J=\gcd(F,G)$, taken monic. The [resultant inequality (3)](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) at width $4N$ gives
~~~math
           \ln|\mathop{\mathrm{Res}}(F/J,G/J)|\le10\epsilon N .           \tag{15}
~~~
Indeed the degrees sum to less than $2N$, the terms for the gcd and least common multiple are nonnegative and shorter lists of shifts have no larger volume.

Given a prefix $y\bmod p^l$ of length $1\le l<t$, take a member $F$ **maximizing** the number of its roots, with multiplicity, satisfying $v_p(\alpha-y)\ge l$. This condition depends only on the prefix. Except at at most $N$ choices for the next digit, none of those roots satisfies $v_p(\alpha-y)>l$ after the digit is specified. Indeed each root rules out at most one digit by the ultrametric inequality. Fix any choice outside that exceptional set.

For any other member $G$, let $q_l$ count its roots with $v_p(\alpha-y)>l$. These roots are absent from the chosen $F$, hence survive in $G/J$. Removing $J$ subtracts the same number of roots in the closed disk from both polynomials. By maximality $F/J$ therefore also has at least $q_l$ roots in the closed disk. Each of the resulting $q_l^2$ differences between roots has valuation at least $l$, and all other differences have nonnegative valuation by monicity. Thus by (15)
~~~math
                          l q_l^2\ln p\le10\epsilon N .                \tag{16}
~~~
The same bound holds for $G=F$ with $q_l=0$. This avoids counting the polynomials in a union bound.

Put
~~~math
     \nu(G)=\min_j(v_p(c_j)+j),\qquad
             G(T)=\sum_j c_j(T-z)^j
~~~
at any integer lift $z$ of $x$. This is the order in $(p,T-z)$ and equals $\sum_\alpha\min(1,v_p(y-\alpha))$ over roots with multiplicities. Indeed take the minimum valuation of the coefficients of $G(y+pT)$ and factor it into linear terms. The minimum is additive on products by scaling to unit coefficient maximum and reducing, and integral translation of the variable preserves the minimum. Hence the value is independent of the lift. Allow infinite valuation of zero.

Summing (16) gives simultaneously for all members $G$
~~~math
       \min(t,v_p(G(y)))\le\nu(G)+\sum_{l=1}^{t-1}q_l
                           \le\nu(G)+C\sqrt\epsilon\,t.                \tag{17}
~~~
Here each root contributes beyond one by at most the number of integer levels strictly below its valuation and below $t$, after truncation at $t$. We may require (17) for every $t\le n$ and every $\epsilon=2^{-j}$ with $j\ge0$ and $2^{-j}\ge u/n^2$. The conditional failure probability per digit per family is at most $N/p$. This gives total failure probability $O(n^4\ln n/p)$.

### The common divisor at the chosen lift

Fix a lift in that good set. Let $\lambda$ be the minimizing cost at threshold $u$ divided by $N$ for the congruence $Z(y)=0\bmod p^t$ at width $N$. We may suppose $a_t(y)$ sufficiently small, since otherwise (12) holds and (13) is inapplicable. Then $u/N\le\lambda\le48a_t(y)$ by integrality and the general binary comparison. Indeed rank below $N$ costs at least $u$, and full rank costs at least $\ln p$. Take a dyadic $\epsilon$ with $\lambda\le\epsilon<2\lambda$ in the range just imposed.

The greatest-rank minimizing lattice $M$ is nonzero. Take the primitive positive-leading gcd $G$ of its rows, of degree $D<N$. As before $G(0)\ne0$ since $y$ is invertible modulo $p^t$. Use the [disjoint shifts argument (7)](one-native-factor-for-all-low-cost-congruences-at-one-multiplier.md#capturing-every-relevant-minimizing-lattice) at width $5N$, retaining the saturation index $I$. This gives
~~~math
             Du+\ln T_G(5N-D)+\ln I\le5N\lambda .                     \tag{18}
~~~
Indeed the lattice of all fitting shifts of $M$ spans the multiples of $G$ over the rationals. After division by $G$, the shifts of a row of original degree $N-1$ supply all its multiples that fit. The other divided rows generate the unit ideal modulo that row and their shifts through exponents below its degree span the quotient. Gauss's lemma identifies the saturation. Start with five disjoint copies of $M$. Adjoining each remaining shift of $M$ costs at most $u$ times the rank increase, by the quotient comparison, giving (18).

Jensen and $u>\lambda$ show $H_G=\ln M(G)\le\lambda$, so both end coefficients are units. Thus $G$ is in the family for $\epsilon$. Although the shifts used in (18) vanish at the lift, $G$ need not. Its additive order on evaluation modulo $p^t$ divides $I$ since it belongs to the saturation. Consequently
~~~math
           (t-v_p(G(y)))_+\ln p\le5N\lambda .
~~~
Combining with (17) yields $\nu(G)\ge t(1-C\sqrt\lambda)$. This excludes constant $G$ for sufficiently small $\lambda$.

### The first digit

Write $G=\prod_i P_i^{b_i}$ in distinct monic irreducibles, $d_i=\deg P_i$, $e_i=\nu(P_i)$ and $S_G=\sum_i d_i b_i^2$. By the [weighted multiplicity bound (6)](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots) applied to (18), $S_G\ll N\lambda$. Use the [discriminant argument for (5)](an-abel-bound-for-ordinary-powers-at-one-lift-of-a-prime-residue.md#a-discriminant-estimate-including-repeated-factors) before the exclusion of cyclotomic factors. It gives
~~~math
              \nu(G)^2-\sum_i b_i^2 e_i
                 \le \frac{S_G\ln N+2D H_G}{\ln p}
                 \ll \lambda t\ln n.                                 \tag{19}
~~~
To recall the argument, form the product of the absolute discriminants to powers $b_i^2$ and of the absolute pairwise resultants to powers $2b_i b_j$. Each pair contributes valuation at least $e_i e_j$ before exponentiation by the Sylvester matrix bound in that reference. The derivative of $P_i$ has order at least $e_i-1$ and unit leading coefficient modulo $p$ since $d_i<N<p$, giving discriminant valuation at least $e_i(e_i-1)$ when $e_i>0$. This gives the left side. A confluent Vandermonde determinant on the roots with multiplicities $b_i$, using Taylor orders $0,\ldots,b_i-1$, gives the square root of the product in absolute value. Its rows of order $j$ at $\alpha$ have norms at most $N^{j+1/2}\max(1,|\alpha|)^D$. Hadamard gives the first numerator.

Each noncyclotomic factor has $b_i\le\lambda/h_N$. Among cyclotomic factors with $e_i>0$ only $\Phi_r$ is possible, where $r$ is the order of $x$. Indeed any index divisible by $p$ would give degree at least $p-1>N$, and all other indices preserve the root order on reduction. This factor has $e_i=1$ by simplicity of the reduced root. Its degree is at least $n/(2(1+\ln n))$ since
~~~math
      \frac r{\varphi(r)}
         \le\prod_{q\mid r,\ q\ {\rm prime}}(1+1/q)
                       \prod_{k\ge2}(1-1/k^2)^{-1}
         \le2(1+\ln r)
~~~
and $r\ge n$. Its contribution to the sum in (19) is therefore $O(\lambda t\ln n)$ by the bound on $S_G$. We conclude
~~~math
            \nu(G)^2\le\nu(G)\lambda/h_N+C\lambda t\ln n,\qquad
            t(1-C\sqrt\lambda)\le\lambda/h_N+C\sqrt{\lambda t\ln n}.
~~~
This proves (12) by $\lambda\le48a_t(y)$. In the regime of (13) the square root errors are $o(t)$, and $a_t(y)=(1+o(1))\lambda$ by (3) for the automorphism orbit of $1$ under multiplication by $y$ modulo $p^t$. This proves (13) and completes the finite-depth argument.

## Sharpness at the minimizing multipliers of the Abel test

Suppose along a sequence of pairs there is a monic irreducible polynomial $P$ of a nontorsion unit with
~~~math
           P(x)=0\bmod p,\qquad H=\ln M(P)\to0,\qquad
                   d\ln n=o(nH),\quad d=\deg P .                      \tag{20}
~~~
If uniform growth fails, (20) holds at every minimizer of the [single-value Abel test on its regular scales](a-sharp-tauberian-threshold-for-one-value-at-one-multiplier.md#which-bit-lengths-are-regular) by (8) and (10) there. In its notation $H\sim h(\ln2)/3$ and $d\ln n\ll nhE\ln n=o(nh)$.

Fix $0<c<\ln2$. For a proportion at least $1-1/p$ of lifts $y$ the following four partitions of the binary words of width $tn$ coincide for **all** $1\le t\le c/H$ at once.

* Evaluation at $y$ modulo $p^t$.
* Reduction modulo $(p,T-z)^t$ at an integer lift $z$.
* The first $t$ Hasse coefficients at $x$ modulo $p$.
* Reduction modulo $P^t$ over the integers.

Indeed $`\ln|\mathop{\mathrm{disc}}P|\le d\ln d+2dH=o(n)`$ by the Vandermonde bound, so $x$ is simple. Thus $v_p(P(y))=1$ outside one choice of the next digit. The resultant estimate from [exact recovery (12)](a-sharp-tauberian-threshold-for-one-value-at-one-multiplier.md#the-ordinary-outputs-and-the-exact-partitions) applies with $w=tn$ and coefficient cap one, since
~~~math
                    tn H+dt\ln(tn)\le cn+o(n)<\ln p .
~~~
Here $t\le c/H=o(n)$ by (20). The Hasse and native partitions therefore coincide. For the scalar assertion, if a nonzero signed difference $Z=P^k B$ with $P\nmid B$ and $k<t$ vanishes at $y$ modulo $p^t$, then $\overline B(x)=0$. This forces $\overline Z$ to vanish to order at least $k+1$ at $x$, contradicting the same recovery estimate at depth $k+1$. Every multiple of $P^t$ vanishes on all three modular readings, and the joint reading determines the Hasse coefficients.

For any Rényi entropy $E_t$ of these common partitions under the uniform binary law, including log support and negative log peak,
~~~math
             E_t=(1+o(1))nt^2 H \qquad(tH\to0).                       \tag{21}
~~~
Indeed the [native peak estimate (5)](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) gives the lower bound. The [confluent Vandermonde calculation for (10)](counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#recovering-the-depths-of-a-fixed-polynomial) at width $tn$ bounds the log volume of the shifts of $P^t$ by $nt^2 H+O(dt^2\ln(tn))$. The Taylor rows at each root have orders below $t$, and the discriminant factor in the denominator has magnitude at least one. Applying (5) at codimension $dt$ adds at most $O(dt\ln(tn))$. Both errors are $o(nt^2 H)$ by (20).

Taking $t=1$ gives $a\sim H$. Thus the leading factor in the first two bounds of (1) is attained throughout $ta\to0$ on the common partitions. For thresholds $\sigma\to0$ with $a=o(\sigma)$, the depth defined in (14) satisfies
~~~math
                               aT\sim\sigma .
~~~
In fact (21) for log support holds uniformly up to depth $2\sigma/a$ and for the median, so for each fixed $0<\epsilon<1$ no depth up to $(1-\epsilon)\sigma/a$ reaches the target, while the ceiling of $(1+\epsilon)\sigma/a$ does.
