# A shorter width for comparison with the full zonotope

## A uniform range

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, minimal polynomial $P$ and log Mahler measure $H$. Write $`S_N(P)`$ for the logarithm of the number of distinct binary sums of its first $N$ powers. Let $`Z_P(N)`$ be the volume of the sum of the segments from zero to these powers, using a fundamental cell of $\mathbb Z[\alpha]$ as the unit of volume. We give an explicit starting width for the [comparison with the full zonotope (4)](the-radial-contribution-and-the-largest-folded-minor.md#statements) in a range of small measures. We estimate the count, without requiring a binary representation of every order point in an inner box.

Put $L=\ln d$ and $\ell=\ln L$. All constants are absolute and $d$ is sufficiently large.

**Theorem.** If $H\le c\ell/L$ for a sufficiently small absolute $c>0$, then

~~~math
 \boxed{\displaystyle
  S_N(P)=\ln Z_P(N)+O\!\left(d(1+\sqrt{HL\ell})\right)
       \qquad\left(N\ge C d\,\frac{L^4}{\ell^2}\right).}              \tag{1}
~~~

In particular the error is $O(d)$ for $H\le 1/(L\ell)$. This includes the scale $H\asymp(\ell/L)^3$. There are no restrictions on quotients of conjugates.

Here is a more flexible version. Let $`h_*`$ be the least positive log Mahler measure of an algebraic unit of degree at most $\lceil dL^2\rceil$. By the [degree estimate (3)](the-second-term-in-the-fourth-root-bound.md),

~~~math
                         (\ell/L)^3\ll h_*\le H .
~~~

Choose $B$ such that

~~~math
 \ell^2\le B\le L,\qquad
          L-d^{-1}\ln|\mathop{\mathrm{disc}}P|\le B .
~~~

Use $B=L$ for arbitrary units. Smaller $B$ are allowed if every positive power of $\alpha$ has degree $d$. Put $\sigma=\max(1,\sqrt{HB\ln B})$. We prove

~~~math
 \boxed{\displaystyle
  H\le c\,\frac{\ln B}{B},\qquad N\ge C\frac{d B\ell}{h_*}
      \quad\Longrightarrow\quad
  S_N(P)=\ln Z_P(N)+O(d\sigma).}                                     \tag{2}
~~~

Thus (1) follows by choosing $B=L$. The power condition holds for Salem numbers by the unique expanding root, since all power fibers have equal cardinality. It also holds at a strict degree record for the log measure. A drop in degree at a power would give a nontorsion unit of no larger log measure in a smaller field by taking the relative norm.

The argument has two parts. First we approximate the original polynomial by a multiple which is optimal for a lattice determinant problem at a small threshold. The key estimate controls the entire volume of the extra factor. Second we use a Gaussian estimate for bits with varying biases to recover the volume at the optimal polynomial.

## Determinants and a multiple near the required length

For a monic integral polynomial $R$ of degree $`d_R`$ and constant term $\pm1$, let $`T_R(w)`$ be the lattice of integral multiples of $R$ with degree below $w$, with Euclidean coefficient norm. Define

~~~math
 F_R(w)=\ln\det T_R(w),\qquad H_R=\ln M(R),\qquad
 E_R(v)=F_R(v+d_R)-vH_R .
~~~

Here $\det$ denotes covolume in the span. Write $`S_w(R),Z_R(w)`$ for the analogous binary log count and zonotope volume **in the power basis of the quotient by $R$**, including when $R$ has repeated factors. The [complementary minors formula](the-radial-contribution-and-the-largest-folded-minor.md#retaining-the-radial-factors) gives

~~~math
 \ln Z_R(w)=F_R(w)+\ln\mathop{\mathrm{vol}}(\Pi_R[-1/2,1/2]^w),
 \qquad
 S_w(R)\le \ln Z_R(w)+d_R\ln2
         \le F_R(w)+O(d_R\ln(2w/d_R)).                               \tag{3}
~~~

Here $`\Pi_R`$ projects orthogonally off the fitting shifts. The first upper bound attaches unit cells using the first $`d_R`$ columns and the second uses Cauchy–Schwarz on the full minors. We take the log volumes and log count to be zero for $R=1$.

Write $X=dB$. For $v\le d L^{10}$ the [Vandermonde upper bound (8)](the-radial-contribution-and-the-largest-folded-minor.md#retaining-the-radial-factors) gives

~~~math
               E_P(v)\le \tfrac12 d\ln(1+v/d)
                         +\tfrac12 dB+(d-1)H\ll X .                 \tag{4}
~~~

Use a large fixed $`A_0`$ and a small fixed $`c_0>0`$, and put

~~~math
        M=\lceil A_0 X/h_*\rceil,\qquad \lambda=c_0/\ell.
~~~

We have $M\gg d B^2/\ln B$, $M\ll d L^4/\ell^3$ and $H=o(\lambda)$. For $M\le w\le 2M$, minimize

~~~math
         \ln\det J+\lambda(w-\mathop{\mathrm{rank}}J)
                   \qquad(J\subseteq T_P(w))
~~~

over sublattices, choosing greatest rank at ties. Testing the whole lattice bounds the codimension by $(wH+O(X))/\lambda+d=o(w)$. By the [nesting and consecutive widths argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), the codimensions decrease weakly. At some $m\in[M,2M)$ the codimensions at $m,m+1$ coincide and the minimizer at $m$ consists of all fitting shifts of a primitive polynomial $Q$ divisible by $P$, with $Q(0)\ne0$. Saturation in the integer lattice holds here since the ambient relation kernel is saturated.

Put $k=\deg Q$. Jensen and Parseval on consecutive orthogonalized shifts give $`\ln\det T_Q(m)\ge(m-k)H_Q`$, including the leading coefficient in the measure. Testing $P$ gives

~~~math
       (\lambda-H)(k-d)+(m-k)(H_Q-H)\le E_P(m-d)\ll X .
~~~

Consequently $`k\ll dB\ell<dL^2`$ and $`H_Q=o(1)`$, forcing monicity after a sign change and unit constant term. Any additional nontorsion factor would cost at least $`(m-k)h_*\ge A_0 X/2`$, impossible for large enough $`A_0`$. Thus

~~~math
 Q=P A,\quad A\text{ a product of cyclotomic polynomials},\quad
 a=\deg A=k-d,\quad g=m-k,\qquad
 E_Q(g)+(\lambda-H)a\le E_P(m-d).                                   \tag{5}
~~~

The constants in (4) are independent of $`A_0`$ since we take $d$ sufficiently large after fixing the constants. Repeated cyclotomic factors are allowed.

## The cost of the cyclotomic part

We show that, for $`n=\lceil C_0 m\ell\rceil`$ with $`C_0`$ a sufficiently large absolute constant,

~~~math
      Y:=E_A(m)\ll d\sigma,\qquad
          S_n(A)\ll d\sigma,\qquad
          F_Q(n)\ge F_P(n)-O(d\sigma).                                \tag{6}
~~~

We can assume $a>0$. We give details of the averaging because (5) alone allows a much larger cost. We use the [common density method for cyclotomic factors](../2026-12-19/the-cyclotomic-excess-at-a-slow-binary-minimum.md#a-density-shared-by-all-the-prime-strides) at a width chosen by degree and measure.

Initially $Y\ll X$ by [cyclotomic removal (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison), using (5), $g\asymp m$ and subadditivity of $`E_Q`$. The excesses are nondecreasing and concave in the number of shifts, starting at zero, by shifting the preceding orthogonalization trial and using Jensen. The disjoint consecutive power bases bound gives

~~~math
      E_A(m)\ge\tfrac a2\ln\lfloor(m+a)/a\rfloor\gg a\ln(m/a).
~~~

Indeed the Gram matrix of the remainder columns contains the sum of these many positive matrices of determinant one. Also $m/a\gg B/(\ell\ln B)$, so $\ln(m/a)\ge 0.4\ln B$ for sufficiently large $d$. The [angular width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
           E_A(w)\asymp Y\quad
      \text{if }\quad \ln(w/a)\asymp\ln(m/a),                         \tag{7}
~~~

with constants depending only on the two absolute comparison factors. Indeed in either direction the upper estimate at the larger width is a constant times the excess plus the degree at the smaller width, and the latter degree is absorbed by the disjoint bases estimate.

### The prime strides

Take $J=B\ln B/\sigma$ and primes $q\in[J,2J]$ on which $\alpha^q$ has degree $d$. There are $t\gg B/\sigma$ such primes. Indeed $\sigma\le\max(1,\sqrt c\ln B)$, so $\ln J\asymp\ln B$. In the power-stable case the prime number theorem suffices. Otherwise $B=L$. A bad prime with degree drop $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$ satisfies $2\le e\le q$. If $e=q$ it divides $d$. If $`e<q`$ take the relative norm $u$ of $\alpha$ in the smaller field. Then $u^q=(\alpha^q)^e$. Bézout on $e,q$ gives a $`q`$th root of $\alpha^q$ in this field, so $\mathbb Q(\alpha)$ contains a primitive $`q`$th root of unity. The product of $q-1$ over all bad primes of this second type is at most $d$, by the degree of the compositum of the cyclotomic fields. Thus the two types together cost $O(L/\ln J)$ primes. Since $J\ge L/\sqrt c$ for large $d$, taking $c$ small gives the claim.

Let $`P_q`$ be the minimal polynomial of $\alpha^q$. These polynomials are pairwise coprime since their log measures are $qH$. For $m/3\le v\le n$ the [powered layer bound (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md) with block width $2v$ and (4) give

~~~math
              E_{P_q}(v)\le E_P(2qv)+qdH\ll X,
~~~

since $qH\le2\sigma$, and $2qn\le dL^{10}$. For $`A=\prod_l\Phi_l^{a_l}`$ put $`A'_q=\prod_l\Phi_l^{a_{ql}}`$. Then

~~~math
       A(T)\mid A(T^q) A'_q(T^q),\qquad
       \deg A'_q\le a/(q-1),\qquad E_{A'_q}(v)\ll Y/q.                \tag{8}
~~~

Indeed at orders prime to $q$ use the first factor for divisibility and at orders divisible by $q$ use the second. The degree estimate follows from $\varphi(ql)\ge(q-1)\varphi(l)$. At a primitive $`l`$th root all but at most one of the $q$ preimages have order $ql$. The second through the penultimate powered layers therefore all equal $`A'_q`$. Apply the same layer bound to obtain $`(q-2)E_{A'_q}(v)\le E_A(2qv)\ll Y`$ by (7).

### A mixed term at all the needed widths

Use the [density formula (2) and folded resultant comparison](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials). In turns put $`V(x)=-\ln|2\sin\pi x|`$, $`\mathcal B(u,w)=\int (V*u)\,dw`$ and $\mathcal E(u)=\mathcal B(u,u)$. The last form is nonnegative by Fourier expansion. Each root $z$ contributes to $`\mu_R`$ a Poisson probability at its angle of radius $`\exp(-|\ln|z||)`$, a point mass at modulus one. For $`v/d_R`$ sufficiently large,

~~~math
 \mathcal L_R(v)=
 \max_{0\le \nu\le v+d_R,\ \int\nu=d_R}
       \left(\mathcal B(\mu_R,\nu)-\tfrac12\mathcal E(\nu)\right)
                       \in[E_R(v),E_R(v)+d_R/2].
~~~

An optimizer $`\nu_R`$ satisfies $`V*\nu_R\le V*\mu_R+\delta_R`$ and $`\mathcal L_R(v)=v\delta_R+\mathcal E(\nu_R)/2`$ with $`\delta_R\ge0`$. For coprime monic integer unit polynomials $R,W$ we have $`\mathcal B(\mu_R,\mu_W)\le d_W H_R+d_R H_W`$. For a constant polynomial take its measures and costs zero.

Fix $m/3\le v\le n$ and take $`\nu=\nu_P`$ at this width. We have $`\delta_P\ll X/m\ll h_*\le H`$. For each selected prime let $`\rho_q`$ be the pushforward of $\nu$ under multiplication by $q$. It still has mass $d$ and cap $v+d$. Summing the pointwise comparison over the preimages of a point gives $`V*\rho_q\le V*\mu_{P_q}+q\delta_P`$ by the product formula for the sine. Testing $`\mathcal L_{P_q}(v)`$ with $`\rho_q`$ gives

~~~math
  \tfrac12\mathcal E(\rho_q)\le\mathcal L_{P_q}(v)+dq\delta_P\ll X.
~~~

For distinct $q,q'$ the pointwise comparisons and coprimality give $`\mathcal B(\rho_q,\rho_{q'})\le d(q+q')(H+\delta_P)\ll d\sigma`$. Consequently

~~~math
        \mathcal E\left(t^{-1}\sum_q\rho_q\right)
                          \ll X/t+d\sigma\ll d\sigma .                \tag{9}
~~~

The quotient in (8) is cyclotomic of degree $O(qa)$ and hence coprime to $P$. Pairing it with $\nu$ costs at most $`O(qa(H+\delta_P))`$ on the upper side. Since substitution of $T^q$ composes the potential with multiplication by $q$, this gives

~~~math
         \mathcal B(\nu,\mu_A)
             \ge\mathcal B(\rho_q,\mu_A)+\mathcal B(\rho_q,\mu_{A'_q})
                       -O(a\sigma).
~~~

In both terms on the right replace the second measure by its optimizer at $v$. The loss is at most $`d(\delta_A+\delta_{A'_q})\ll dY/m`$ by (7), (8). Average over $q$. On the first term use (9) and Cauchy–Schwarz for the energy, on the second use the individual estimates and $X/q\ll d\sigma$. We obtain

~~~math
       \mathcal B(\nu,\mu_A)
             \ge -C_1\left(\sqrt{d\sigma Y}+a\sigma+dY/m\right).
                                                                         \tag{10}
~~~

### Paying for the extra degree

For an integer $b$ between $1$ and $g/2$, set $v=g-b$. Suppose $\ln(b/a)\ge\frac14\ln(m/a)$. Test $`\mathcal L_Q(g)`$ with the sum of $\nu$ at $v$ and the optimizer $\eta$ for $A$ at $b$. The allowed masses and caps add exactly. The extra terms are $`\mathcal B(\nu,\mu_A)+\mathcal B(\mu_P-\nu,\eta)`$, with the second at least $`-a\delta_P`$. From (7) and (10),

~~~math
 E_Q(g)\ge E_P(v)+c_1Y-
         O\!\left(\sqrt{d\sigma Y}+a\sigma+dY/m+d+a\right).
~~~

All comparison constants here may be taken independent of $c$ for sufficiently large $d$. Absorb the square root by paying $O(d\sigma)$. Since $Y\gg a\ln B$ and $\sigma\le 1+\sqrt c\ln B$, the terms proportional to $a$ are absorbed by choosing $c$ sufficiently small. By (5) and concavity of $`E_P`$,

~~~math
       Y\ll d\sigma+E_P(m-d)-E_P(v)
          \ll d\sigma+ X(a+b)/m.
~~~

The $Xa/m$ term is also absorbed, since $X/m\ll H$. We apply this twice.

* First take $b=\lfloor g B^{-1/4}\rfloor$. The log ratio condition follows from $\ln(m/a)\ge0.4\ln B$. This yields $Y\ll dB^{3/4}$, hence $a\ll dB^{3/4}/\ln B$.
* Now $\ln(m/a)\ge(5/4)\ln B-O(1)$ by $m\gg dB^2/\ln B$. To obtain the ratio condition for $b=\lfloor g\sigma/B\rfloor$, use the same comparison with the fixed fraction $1/8$ in place of $1/4$. Indeed $\ln(b/a)\ge\ln(m/a)-\ln B-O(1)$. Choosing $c$ small enough for both comparisons gives $Y\ll d\sigma$.

By (7) and (3), $`S_n(A)\ll Y`$, since $a\ln(2n/a)\ll Y$. Finally take $v=n-k$ in (10). Test $`\mathcal L_Q(v)`$ with $\nu$ plus the constant density $a$. This adds the needed mass and cap at no energy cost, so

~~~math
       E_Q(n-k)\ge E_P(n-k)-O(d\sigma).
~~~

By concavity the increase to $`E_P(n-d)`$ costs $O(aX/n)$ and the linear terms differ by $aH$. This proves (6).

## Binary sums with varying means

Here is the support estimate used at the multiple $Q$. For any monic integer polynomial $Q$ of degree $k$ with unit constant term, let $`k<m<n`$ and assume

* every rank-$`j`$ sublattice of the dual of $`T_Q(m)`$ in its span has determinant at least $e^{-j\lambda}$,
* $`F_Q(m+1)-F_Q(m)\le\lambda`$.

For sufficiently small $\lambda,m/n>0$, we have

~~~math
 \boxed{\displaystyle S_n(Q)\ge \ln Z_Q(n)-
        O\!\left(k+m e^{-c_2 n/m}+n e^{-c_2/\lambda}\right).}         \tag{11}
~~~

We verify the needed uniformity in the binary biases. Let the bits be independent with probabilities $`(1+v_i)/2`$ of one, $`|v_i|\le 1/100`$. The collision probability at $Q$ is at most

~~~math
            \exp\left(-F_Q(n)+O(k+m e^{-c_2 n/m}+n e^{-c_2/\lambda})\right).
                                                                         \tag{12}
~~~

Use the [Gaussian slice estimate (1)](a-gaussian-upper-bound-on-each-slice-of-the-collision-integral.md) with $`\Lambda=T_Q(n)`$, so the projected group in that estimate is zero. Here are the changes for the varying biases. At a turn $`|y|\le1/2`$, the squared absolute value of the bit factor satisfies

~~~math
 \cos^2(\pi y)+v_i^2\sin^2(\pi y)
                  \le \exp(-0.95\pi^2 y^2-12y^4).
~~~

Indeed for $y\ne0$ the difference between the right side and $\exp(-\pi^2 y^2-\pi^4 y^4/6)$ is at least $0.05\pi^2y^2\exp(-\pi^2/4-\pi^4/96)$, more than $10^{-4}\pi^2y^2$. The exponential $\exp(-\pi^2 y^2-\pi^4 y^4/6)$ bounds $\cos^2(\pi y)$ by integrating $\tan x\ge x+x^3/3$.

Use quadratic coefficient $0.95\pi^2$ and penalty $12y^4$ for the slice minimum in that proof. Convexity leaves the same centered Gaussian comparison with the new coefficient, changing its integral by a factor $0.95^{-k/2}$. For the enlargement, $12(1/2-2/500)^4>\ln2$ as needed for the half-weight cutoff. Retain the Gaussian coefficient $4\pi^2/5$ in the enlarged integrals and give the initial interval weight $q=n/(20m)$ instead of $n/(10m)$. The expected quadratic coefficient is then at most

~~~math
       (4\pi^2/5)(1+2qm/n)<0.95\pi^2.
~~~

Thus the Jensen comparison still applies. The normalized integral bound in the last section of the cited proof costs $`O(m e^{-c_2 n/m}+n e^{-c_2/\lambda})`$ in the logarithm, since $q$ remains proportional to $n/m$. This proves (12).

Write $`\Pi=\Pi_Q`$ at width $n$ in orthonormal coordinates. Take $`X_0`$ uniform on $\Pi[-1/100,1/100]^n$, and choose a measurable preimage $v$ in the cube. For example enumerate the finitely many candidate vertices of the fiber defined by the equations and active cube constraints and use the first feasible one. Conditional on $`X_0`$, draw independent signs of means $`v_i`$ and let $W$ be their projection by $\Pi$. Equality of two projections is exactly equality of the readings modulo $Q$, and changing signs to bits is affine. Thus the support of $W$ has log size at most $`S_n(Q)`$. The conditional Shannon entropy of $W$ is at least the negative log collision bound from (12) since this holds for each choice of $v$.

We have $`\mathbb E\|X_0-W\|^2\le k`$ by conditional centering, independence and the trace of the projection. Therefore the conditional differential entropy of $`X_0`$ given $W$ is at most $O(k)$ by the Gaussian entropy bound applied to $`X_0-W`$. The densities exist because $`X_0`$ has density and $W$ has finite support. On the other hand the differential entropy of $`X_0`$ is $`\ln Z_Q(n)-F_Q(n)-k\ln50`$ by (3). Adding the mutual information to the conditional Shannon entropy proves (11). This uses all the coordinates for the bias variation in the [projected input volume argument](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#keeping-the-whole-projected-input-volume).

In our application both assumptions for (11) follow from optimality of $`T_Q(m)`$ at threshold $\lambda$. Indeed comparing with any primitive sublattice bounds the determinant of every orthogonal quotient by $e^\lambda$ per rank, giving the dual condition. Omitting the last fitting shift bounds $`F_Q(m)-F_Q(m-1)`$ by $\lambda$, and these increments are nonincreasing. Fix $`c_0`$ small and $`C_0`$ large so that both exponential errors in (11) are $O(d)$, using $m,n\ll d L^5$ and $\ell=\ln L$. By (6), $a\ll d\sigma/\ln B\ll d$. It follows that

~~~math
                           S_n(Q)\ge \ln Z_Q(n)-O(d).                \tag{13}
~~~

## Returning to the original polynomial

In width $n$ the image space of $`\Pi_P`$ is contained in that of $`\Pi_Q`$. Write $`K_R=\Pi_R[-1/2,1/2]^n`$ and let $`W_0`$ be the orthogonal complement of the smaller image inside the larger one. The volume of the central section $`K_Q\cap W_0`$ in $`W_0`$ is at least $e^{-O(k)}$ by the [central section estimate after (14)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#passing-to-the-later-polynomial). To recall the estimate, a uniform cube point projected to the larger space has density at most $e^{k/2}$ and second moment $k/12$. Thus $`K_Q`$ intersected with the ball of radius $\sqrt{k}$ has volume at least $e^{-O(k)}$. Its projection to the smaller space has volume at most $(C\sqrt{k/d})^d\le e^{O(k)}$. Some parallel section has volume at least $e^{-O(k)}$, and subtracting a point of that section and halving gives the central bound by symmetry.

Above each point of $`K_P/2`$ take a lift in $`K_Q/2`$ and add half this central section. The result lies in $`K_Q`$. Integrating the section volumes gives

~~~math
 \ln Z_Q(n)-F_Q(n)=\ln\mathop{\mathrm{vol}}K_Q
            \ge\ln\mathop{\mathrm{vol}}K_P-O(k)
            =\ln Z_P(n)-F_P(n)-O(k).
~~~

Since $P,A$ are coprime over the rationals, the two readings modulo $P$ and $A$ determine the reading modulo $Q$. Thus (6) and (13) give

~~~math
            S_n(P)\ge S_n(Q)-S_n(A)\ge\ln Z_P(n)-O(d\sigma).
~~~

This also covers $A=1$.

Finally $`S_n(P)\le nH+O(X+d\ln(2n/d))=o(n)`$ by (3), (4). Apply the [two-endpoint volume comparison (1)](two-endpoint-volumes-and-the-binary-count-at-every-later-width.md#transfer-of-the-volume-ratio) with earlier width $n$. At every $N\ge n$ it gives

~~~math
             S_N(P)-\ln Z_P(N)\ge S_n(P)-\ln Z_P(n)-O(d).
~~~

This proves (2) since $`n\ll dB\ell/h_*`$ and (3) gives the opposite bound.

## Uniformity over all digit sizes

Under (2) let $`B_N`$ now denote the ordinary binary sumset at $\alpha$, and let $`j\cdot B_N`$ be the sum of $j$ copies. Uniformly over all integers $j\ge1$,

~~~math
 \boxed{\displaystyle
   \ln|j\cdot B_N|=\ln Z_P(N)+d\ln j+O(d\sigma),\qquad
   d\ln(3/2)\le \ln\frac{|B_N+B_N|}{|B_N|}\ll d\sigma .}             \tag{14}
~~~

Indeed attach the unit cube $C=[0,1]^d$ in power coordinates. The first $d$ bits supply all its vertices. Thus the upper bound follows from containment of $`j\cdot B_N+C`$ in the $(j+1)$-fold dilate of the zonotope. For $t=\lfloor(j+1)/2\rfloor$, the dilation by $t$ of $`B_N+C`$ is contained in $`(2t-1)\cdot B_N+C`$ since $tC$ tiles by $C$ at sums of $t-1$ vertices. This gives $`|j\cdot B_N|\ge t^d |B_N|`$ by volume and proves the first estimate. For the lower bound at $j=2$, the same dilation by two gives $`|B_N+B_N+\{0,1\}^d|\ge 2^d|B_N|`$. Adjoining the vertices one coordinate direction at a time costs at most $4/3$ per direction, since on every parallel line the current set is a union of integer intervals of length at least three from the two original copies of the corresponding bit.

In particular for $B=L$, $H\le1/(L\ell)$ and $N$ as in (1), the logarithmic doubling cost is comparable to $d$. The same holds at any reduction to an $N$-bit prime since $`d\ln(2N)+NH<\ln p`$ for large $d$, by the lower bound on $N/d$. This bounds the log absolute norm of any nonzero ternary difference and hence preserves both counts.

The [angular obstruction](the-radial-contribution-and-the-largest-folded-minor.md#what-a-uniform-width-would-imply) forces a starting width at least of order $dH^{-1/3}$ for an error $O(d)$ as $H$ tends to zero. The starting width here is still larger. The estimates leave the uniform positive lower bound on $H$ open.
