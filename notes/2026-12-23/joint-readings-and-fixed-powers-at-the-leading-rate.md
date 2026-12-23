# Joint readings and fixed powers at the leading rate

Read one binary word at several algebraic units. Under the leading-rate hypothesis below, the logarithm of the joint support is the sum of the individual logarithms up to a lower order error **in the excess over the measure term**. The same conclusion holds for Shannon entropy. It persists after any common fixed power for which the resulting minimal polynomials stay distinct.

## The two conclusions

Take fixed positive integers $r,k$. Let $n\to\infty$ and put

~~~math
        J=\ln n,\qquad h=\frac94\left(\frac{\ln J}{J}\right)^3.
~~~

For $1\le i\le r$ let $`P_i`$ be the monic irreducible polynomial of a nontorsion algebraic unit $`\alpha_i`$, of degree $`d_i`$ and log Mahler measure $`H_i`$. Assume each polynomial is reduced, meaning that no quotient of distinct roots is a root of unity. Denote the polynomial on the $`k`$th powers of the roots by $`P_{i,k}`$. It is still irreducible of degree $`d_i`$ and has log measure $`kH_i`$. Suppose

~~~math
     \ln d_i\sim J,\qquad H_i\sim h,\qquad
     B:=\sum_i d_i,\qquad BJ=o(nh),\qquad
     P_{i,k}\ \text{pairwise distinct}.                              \tag{1}
~~~

The degrees need not have bounded ratios. Let $`b_0,\ldots,b_{n-1}`$ be independent fair bits and set

~~~math
              X_i=\sum_{j=0}^{n-1} b_j\alpha_i^{kj},
              \qquad X=(X_1,\ldots,X_r).
~~~

Write $S$ for log support size, $\mathcal H$ for Shannon entropy in nats, $b$ for minus the log collision probability and $A$ for minus the log largest atom.

**Joint reading.** For each $`\mathcal D\in\{S,\mathcal H,b,A\}`$ we have

~~~math
     \boxed{\displaystyle
       \mathcal D(X)=nk\sum_i H_i+\tfrac12 BJ+o(BJ)
           =\sum_i \mathcal D(X_i)+o(BJ).}                                   \tag{2}
~~~

In particular for two readings of degrees $d,f$ at $k=1$, the mutual information is $o((d+f)J)$. Two [ordinary minima at the leading rate](mixed-resultants-of-ordinary-minima-at-the-leading-rate.md#actual-minima-at-nearby-binary-lengths) at the same length with distinct reduced lifts satisfy (1) at $k=1$. Indeed (12)–(13) there give $`H_i\sim h`$ and $`d_i J=o(nh)`$, with equality of the binary partitions before and after lifting. The two primes may differ. Distinctness at power $k$ is essential since a sign change disappears at an even power.

**Fixed powers.** For a single reduced $P$ of degree $d\to\infty$ and log measure $H$, the density test recovers the [earlier fixed-power discriminant bound](../2026-12-21/a-simultaneous-inequality-for-all-rational-power-ratios-and-rotations.md#transfer-to-the-original-prime-and-to-fixed-powers)

~~~math
    \boxed{\displaystyle
       H\sim\frac94\left(\frac{\ln\ln d}{\ln d}\right)^3
       \quad\Longrightarrow\quad
       \ln|\mathop{\mathrm{disc}} P_k|=o(d\ln d)
                    \quad\text{for every fixed }k\ge1 .}            \tag{3}
~~~

Here $`P_k`$ denotes the polynomial on the $`k`$th powers. This statement needs no minimizing property or prescribed word length. Both conclusions are conditional on the indicated asymptotics. They do not establish that a sequence attaining the leading coefficient exists or rule one out.

## Covolumes and circle densities

For a monic integral polynomial $R$ with unit constant term write $`d_R=\deg R`$, $`H_R=\ln M(R)`$ and $`E_R(w)`$ for the log covolume of the first $w$ coefficient shifts less $`wH_R`$. It is nonnegative and nondecreasing by Jensen on the monic orthogonal residuals. For squarefree $R$ the [Vandermonde estimate (8)](../2026-12-21/the-radial-contribution-and-the-largest-folded-minor.md#retaining-the-radial-factors) gives

~~~math
  2E_R(w)\le d_R\ln(w+d_R)-\ln|\mathop{\mathrm{disc}} R|+2(d_R-1)H_R.  \tag{4}
~~~

Indeed the power basis remainder matrix on $`w+d_R`$ columns has row volume $`\exp(wH_R+E_R(w))`$ by complementary minors. Evaluation at the roots multiplies the volume by the square root of the absolute discriminant. Hadamard gives (4), also for reducible squarefree $R$. For $`n\ge d_R`$ the [unit cube packing bound (3)](../2026-12-21/a-shorter-width-for-comparison-with-the-full-zonotope.md#determinants-and-a-multiple-near-the-required-length) bounds the log support of binary remainders by

~~~math
      (n-d_R)H_R+E_R(n-d_R)+O(d_R\ln(2n/d_R)).                      \tag{5}
~~~

On the unit circle in turns use $`V(x)=-\ln|2\sin\pi x|`$ and the bilinear form

~~~math
    \mathcal B(u,z)=\int(V*u)\,dz,\qquad
       \|u\|^2=\mathcal B(u,u)=\sum_{l\ge1}|\widehat u(l)|^2/l
~~~

for real densities, using the integral also for measures when finite. Each root $z$ of $R$ contributes to $`\mu_R`$ the Poisson probability at its angle of radius $`\exp(-|\ln|z||)`$, a point mass for radius one. For $`w/d_R`$ sufficiently large, the [density formula (2)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) gives an optimizer $`\nu_R`$ and a number $`\delta_R\ge0`$ with

~~~math
 \begin{aligned}
   \mathcal L_R(w)
       &=\max_{0\le u\le w+d_R,\ \int u=d_R}
            \left(\mathcal B(\mu_R,u)-\tfrac12\|u\|^2\right)
         =w\delta_R+\tfrac12\|\nu_R\|^2,
   \\ E_R(w)&\le\mathcal L_R(w)\le E_R(w)+d_R/2,\qquad
         V*(\mu_R-\nu_R)\ge-\delta_R .
 \end{aligned}                                                       \tag{6}
~~~

The potential inequality holds everywhere. For $R=1$ use zero measures and costs. For coprime monic integral unit polynomials the [folded resultant inequality](../2026-12-18/negative-moments-with-an-arbitrary-integral-numerator.md#the-arithmetic-estimate-at-the-optimizing-density) gives

~~~math
   \mathcal B(\mu_R,\mu_S)\le d_S H_R+d_R H_S
                          -\ln|\mathop{\mathrm{Res}}(R,S)|.              \tag{7}
~~~

## Cancellation at the optimal density

Take $v=\lfloor n/(r+1)\rfloor$. Until specified otherwise all optimizers are at width $v$. Write $P$ for one original polynomial, $`P_a`$ for the polynomial on the $`a`$th powers of its roots, $d$ for its degree, $H$ for its log measure and $`\nu=\nu_P`$. By (1), (4) and (6),

~~~math
                 \delta_P\ll dJ/n=o(h).
~~~

For an integer $a\ge1$ write $`\rho_a`$ for the pushforward of $\nu$ by $x\mapsto ax$ modulo one. Its density is the average over the $a$ preimages, so its mass and cap stay $d$ and $v+d$. The same pushforward applied to $`\mu_P`$ gives $`\mu_{P_a}`$. Summing the potential inequality over the preimages and using the product formula for the sine gives

~~~math
                  V*(\mu_{P_a}-\rho_a)\ge-a\delta_P.                 \tag{8}
~~~

Use the [prime weights (7)](mixed-resultants-of-ordinary-minima-at-the-leading-rate.md#the-cancellation-at-one-polynomial). Put $Z=J/\ln J$, $L=\ln Z$ and $Y=4Z^2L/3$. For odd primes $p\le Y$ let $`u_p=3(1-p/Y)/(2Z)`$. The prime number theorem gives

~~~math
    U=\sum_p u_p\sim Z/2,\qquad W=\sum_p p u_p\sim 2Z^3L/9,\qquad
    \sum_p u_p^2\sim1/2,\qquad \sum_p u_p\ln p\sim ZL\sim J.
~~~

For $a=1$ or any such prime, test (6) for $`P_a`$ with $`\rho_a`$ and use (8). By (4), uniformly,

~~~math
     \|\rho_a\|^2\le 2\mathcal L_{P_a}(v)+2da\delta_P
                    \le (1+o(1))dJ
~~~

since $Yh=o(1)$. Distinct indices give coprime polynomials by the distinct log measures. For $`p>q`$ in this index set, allowing $q=1$, (7)–(8) give

~~~math
   \mathcal B(\rho_p,\rho_q)
      \le d(p+q)(H+\delta_P)-d\mathbf 1_{q=1}\ln p .
~~~

Here $`P_p\equiv P\bmod p`$ by Frobenius, so the norm of $`P_p(\alpha)`$ for a root $\alpha$ of $P$ is divisible by $p^d$. Put $`T=\nu+\sum_p u_p\rho_p`$. Keeping the possible loss in the first diagonal term gives

~~~math
 \begin{aligned}
  \|T\|^2+dJ-\|\nu\|^2
    &\le dJ\left(1+\sum_p u_p^2+o(1)\right)
       +2d(H+\delta_P)(1+U)(1+W)-2d\sum_p u_p\ln p
    \\ &=o(dJ).
 \end{aligned}
~~~

The three contributions divided by $dJ$ tend to $3/2,1/2,-2$ since $H\sim9/(4Z^3)$. The upper bound on $`\|\nu\|^2`$ and nonnegativity therefore give

~~~math
       \|T\|^2=o(dJ),\qquad
       \|\nu\|^2\sim dJ,\qquad \mathcal L_P(v)\sim dJ/2 .            \tag{9}
~~~

### Testing an additional polynomial

Suppose $R$ is squarefree of degree $O(B)$ and log measure $O(h)$, and coprime to all $`P_p`$ for the odd primes used above. Then

~~~math
                      \mathcal B(\nu,\mu_R)\ge-o(BJ).               \tag{10}
~~~

Indeed $`\mathcal L_R(v)\ll BJ`$ by (4), so $`\delta_R=o(h)`$. By (6), (9) and Cauchy–Schwarz,

~~~math
    \mathcal B(T,\mu_R)\ge -\|T\|\|\nu_R\|-d(1+U)\delta_R
                              \ge-o(BJ).
~~~

On the other hand (7)–(8) give

~~~math
    \sum_p u_p\mathcal B(\rho_p,\mu_R)
        \le d_R W(H+\delta_P)+d U H_R=O(B\ln J)=o(BJ).
~~~

Subtract the last inequality. In the one-polynomial application of (10) one can use $B=d$ throughout.

## Preserving the excess at fixed powers

For any monic unit polynomial $R$ we have

~~~math
       (V*\mu_{R(X^k)})(x)=(V*\mu_R)(kx)
~~~

by the log modulus formula on the circle. For the present $P$ the roots of $`P_k(X^k)`$ are all $k$ rotations of the roots of $P$ by $`k`$th roots of unity. They are distinct by reducedness. Put $`R=P_k(X^k)/P`$. This integral polynomial has degree $(k-1)d$, log measure $(k-1)H$ and all its roots have the same absolute logarithmic height $H/d$. Thus $R$ is coprime to $`P_p`$ for every prime $p$, and (10) gives $`\mathcal B(\nu,\mu_R)\ge-o(dJ)`$.

Write $`\nu^{(t)},\mu^{(t)}`$ for $`\nu,\mu_P`$ rotated by $t/k$ turns, $`0\le t<k`$, and $`\sigma=\sum_t\nu^{(t)}`$. Then $`\sigma(x)=k\rho_k(kx)`$ and $`\|\sigma\|^2=k\|\rho_k\|^2`$ by Fourier expansion. Consequently

~~~math
 \begin{aligned}
 k\left(\mathcal B(\mu_{P_k},\rho_k)-\tfrac12\|\rho_k\|^2\right)
   &=\mathcal B(\mu_{P_k(X^k)},\sigma)-\tfrac12\|\sigma\|^2
   \\ &=k\mathcal L_P(v)+\tfrac k2\mathcal B(\mu_R,\nu)
       +\tfrac12\sum_{s\ne t}
              \mathcal B(\mu^{(t)}-\nu^{(t)},\nu^{(s)}).
 \end{aligned}
~~~

Indeed in the expansion the ordered pairs with $s\ne t$ supply $`k\mathcal B(\mu_R,\nu)`$ before subtracting the energy. The last sum is bounded below by $`-k(k-1)d\delta_P`$ by (6). Thus the specific admissible density $`\rho_k`$ satisfies

~~~math
       \mathcal B(\mu_{P_k},\rho_k)-\tfrac12\|\rho_k\|^2
                      \ge dJ/2-o(dJ).                              \tag{11}
~~~

By (4) and (6) this forces $`\ln|\mathop{\mathrm{disc}} P_k|=o(dJ)`$. For (3) choose $n=\lceil d(\ln d)^6\rceil$ with $r=1$. All assumptions of (1) then hold and $J\sim\ln d$.

For another original polynomial $Q$ of degree $f$, the roots of $`Q_k(X^k)`$ have height $`H_Q/f`$. If this polynomial shared a root with $`P_p`$ then $`P_{pk}`$ and $`Q_k`$ would share a root after taking $`k`$th powers, hence be equal by irreducibility. This forces $`pH=H_Q`$, impossible for all large $n$ and all primes $p$ by (1). Applying (10) to $`Q_k(X^k)`$ gives

~~~math
       \mathcal B(\rho_k,\mu_{Q_k})
                =\mathcal B(\nu,\mu_{Q_k(X^k)})\ge-o(BJ).           \tag{12}
~~~

Each $`Q_k(X^k)`$ is squarefree by reducedness. Write $`\rho_{i,k}`$ for the pushforward belonging to $`P_i`$.

## The multiple supplied by the binary reading

Set $`F=\prod_i P_{i,k}`$. Two words have the same joint reading precisely when their difference is a multiple of $F$, by the pairwise distinctness in (1) and monic division. In particular $`d_F=B`$ and $`H_F=k\sum_i H_i`$. By (4)–(5), since $\ln(n/B)=o(J)$,

~~~math
        A(X)\le b(X)\le\mathcal H(X)\le S(X)
                             \le nH_F+\tfrac12 BJ+o(BJ).             \tag{13}
~~~

Use the [ordinary comparison (1)](../2026-12-21/a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-ordinary-cost-and-the-cost-of-higher-derivatives) and [peak bound (9)](../2026-12-21/a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#retaining-the-initial-bits-in-fourier-inversion) in the integral polynomial model at $F$. We have $t=b(X)/n=O(h)$ by (13) and (1). There is a monic unit multiple $G$ of $F$ of degree $`D<n`$ with $`H_G\ll t`$. For $`X_0=E_G(n-D)`$ the estimates give

~~~math
      D\ln(1/t)\ll X_0,\qquad
      A(X)\ge nH_G+(1-o(1))X_0-O(nH_G e^{-c/H_G}).
~~~

The exponential error is $o(1)$ since $Jh=o(1)$. Thus

~~~math
    n(H_G-H_F)+(1-o(1))X_0\le BJ/2+o(BJ),\qquad
    D\ll BJ/\ln J=o(BJ).                                            \tag{14}
~~~

A nontorsion factor in $G/F$ would cost at least $(1-o(1))h$ in log measure by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md), using degree at most $n$. For bounded degrees the same conclusion follows from finiteness at bounded measure and the root of unity criterion. This contradicts (14) by $BJ=o(nh)$. Hence

~~~math
       G=FC,\qquad C\ \text{cyclotomic, allowing repetitions},\qquad
       A(X)\ge nH_F+E_G(n-D)-o(BJ).                                \tag{15}
~~~

We show that $C$ cannot lower the excess at the scale $BJ$.

## The cyclotomic terms

Put $a=\deg C$. Assume $`a>0`$ since otherwise these terms vanish. First $`\mathcal L_C(v)\ll BJ`$. Indeed $`\mathcal L_G(v)\ll BJ`$ by (6), (14) and $v\le n-D$ for large $n$, and $`\mathcal L_F(v)\ll BJ`$ by (4). Use the [density comparison (3)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) at the same $v$. For $R=G,F$,

~~~math
  |\mathcal B(\nu_C,\mu_R)|
          \le 2\sqrt{\mathcal L_C(v)\mathcal L_R(v)}+3\mathcal L_R(v).
~~~

Subtracting the two potentials gives the claim since $`\mathcal B(\nu_C,\mu_C)\ge\mathcal L_C(v)`$.

For $`A_0=C(X^k)`$ we also have $`\mathcal L_{A_0}(v)\ll BJ`$, since splitting the $kv$ shifts into $k$ orthogonal residue classes gives $`E_{A_0}(kv)=kE_C(v)`$ and $a=o(BJ)$. We will prove

~~~math
        \mathcal B(\rho_k,\mu_C)
             =\mathcal B(\nu,\mu_{A_0})\ge-o(BJ).                   \tag{16}
~~~

Here are the details of the [prime averaging argument (8)–(10)](../2026-12-21/a-shorter-width-for-comparison-with-the-full-zonotope.md#the-prime-strides) at this scale. Let $`a_0=ka`$. Use primes $J\le q\le2J$, of which there are $s\to\infty$. For $`A_0=\prod_l\Phi_l^{m_l}`$ set $`A'_q=\prod_l\Phi_l^{m_{ql}}`$. Then

~~~math
      A_0(X)\mid A_0(X^q)A'_q(X^q),\qquad
      d_{A'_q}\le a_0/(q-1),\qquad
      \mathcal L_{A'_q}(v)\ll BJ/q.                                \tag{17}
~~~

Indeed at orders prime to $q$ the first factor supplies the multiplicity, and at orders divisible by $q$ the second does. The degree bound follows from $\varphi(ql)\ge(q-1)\varphi(l)$. In the [powered layers (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) all layers from the second to the penultimate equal $`A'_q`$, since at least $q-1$ preimages of a primitive $`l`$th root have order $ql$. Using block width $2v$ gives

~~~math
   (q-2)E_{A'_q}(v)\le E_{A_0}(2qv)\ll BJ.
~~~

The last estimate follows from the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) since $`\ln(v/a_0)\gg\ln J`$ by (1), (14). This proves (17) via (6).

The quotient in the divisibility of (17) is cyclotomic of degree $`O(qa_0)`$. Since the quotient is coprime to $P$, (6)–(7) bound its pairing with $\nu$ from above by $`O(qa_0(H+\delta_P))=o(BJ)`$. Therefore

~~~math
  \mathcal B(\nu,\mu_{A_0})
       \ge \mathcal B(\rho_q,\mu_{A_0})
         +\mathcal B(\rho_q,\mu_{A'_q})-o(BJ).
~~~

Replace the two second arguments on the right by their optimizers via (6), at loss $O(d BJ/v)=o(BJ)$. The second pairing after this replacement has absolute value $`O(\sqrt{dJ\cdot BJ/q})=o(BJ)`$ by (17) and the bound on $`\|\rho_q\|^2`$ above (9). For the first, average over $q$. These primes lie below $Y$, and the same diagonal and off-diagonal bounds as in (9) give

~~~math
     \left\|s^{-1}\sum_q \rho_q\right\|^2
              \ll dJ/s+dJh=o(dJ).
~~~

Cauchy–Schwarz with $`\|\nu_{A_0}\|^2=O(BJ)`$ proves (16).

## The joint test

Use the density $`u=a+\sum_i\rho_{i,k}`$ at width $n-D$ for $G$. Its mass is $D$ and its cap is at most $D+rv\le n$ for large $n$, since $D=o(n)$. The constant $a$ has zero potential. Expanding the test in (6) gives

~~~math
 \begin{aligned}
 \mathcal L_G(n-D)
    &\ge \sum_i\left(\mathcal B(\mu_{P_{i,k}},\rho_{i,k})
                             -\tfrac12\|\rho_{i,k}\|^2\right)
             +\sum_i\mathcal B(\mu_C,\rho_{i,k})
    \\ &\quad+\tfrac12\sum_{i\ne j}
             \left(\mathcal B(\mu_{P_{i,k}},\rho_{j,k})
                  +\mathcal B(\mu_{P_{i,k}}-\rho_{i,k},\rho_{j,k})\right).
 \end{aligned}
~~~

The first sum is at least $BJ/2-o(BJ)$ by (11). Use (16) for the second sum and (12) for the first pairing inside the ordered sum. By (8) the remaining pairing is at least $`-k d_j\delta_{P_i}`$. Since $r,k$ are fixed, (6) and $D=o(BJ)$ now give

~~~math
                         E_G(n-D)\ge BJ/2-o(BJ).
~~~

Substitute in (15) and compare with (13). Applying the result also to each singleton yields (2).

As a further consequence, for a pair of distinct powered polynomials as in (1) with degrees $d,f$,

~~~math
          \ln|\mathop{\mathrm{Res}}(P_{1,k},P_{2,k})|=o((d+f)J).
~~~

Indeed (4)–(5) and the lower bound in (2) force $`\ln|\mathop{\mathrm{disc}} F|=o(BJ)`$, and the discriminant is the product of the two individual discriminants times the squared resultant. Each of these three factors is a nonzero integer.
