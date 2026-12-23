# Prime-power reconstruction of ordinary and higher readings

A binary word read modulo a fixed power of a polynomial has successive readings modulo the lower powers. At the leading rate considered below, one can compute how much of each reading survives in **every finite ring quotient**, up to a lower order error. This gives both a sufficient condition for exact reconstruction on every word and an exponentially small success probability below the threshold.

For the common quotient of two polynomial readings the threshold uses just their resultant. For many simultaneous reductions at powers of primes, it uses the total log prime weight at each precision separately.

## The hypothesis and the finite quotients

Let $P$ be the monic irreducible polynomial of a nontorsion algebraic unit $\alpha$ of degree $d$. Assume that no quotient of two distinct roots of $P$ is a root of unity. Put

~~~math
        H=\ln M(P),\qquad Z=(9/(4H))^{1/3},\qquad L=\ln Z,
        \qquad J=\ln d,\qquad Y=4Z^2L/3 .
~~~

We study the [leading case of the degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md) at lengths $n$ satisfying

~~~math
     H\longrightarrow0,\qquad J\sim ZL,\qquad
     0\lt c_0\le c:=\frac{nH}{dJ}\le c_1<\infty .                         \tag{1}
~~~

Here $`c_0,c_1`$ are fixed. In particular $n/d\asymp Z^4 L$ and $\ln n=J+O(L)$. All assertions are conditional on (1). No existence or minimizing property is assumed for any particular sequence.

Fix a positive integer $t$. Let $`f=\sum_{i=0}^{n-1}\xi_i T^i`$ for independent fair bits $`\xi_i`$. Put

~~~math
      X_s=f\bmod P^s,\qquad
      h_j=nH+(j+1/2)dJ,\qquad
      E_s=\sum_{0\le j\lt s}h_j=snH+s^2dJ/2\qquad(0\le s\le t).
~~~

In particular $`X_0`$ is constant. Work in $B=\mathbb Z[T]$ and write $A=B/(P)=\mathbb Z[\alpha]$. Take **any** ideal $I$ of finite index in $B$ containing $P^t$. Define

~~~math
     R=f\bmod I,\qquad
     I_j=\{b(\alpha): b\in B,\ P^j b\in I\},\qquad
     b_j=\ln[A:I_j]\qquad(0\le j\lt t).                                \tag{2}
~~~

The ideals $`I_j`$ increase, so the $`b_j`$ decrease weakly. Indeed the image of multiplication by $P^j$ on $B/I$ modulo the image of $`P^{j+1}`$ is isomorphic to $`A/I_j`$. The map sends $b(\alpha)$ to $P^j b$ in that quotient. Its kernel is $`I_j`$ since we can change $b$ by any multiple of $P$ without changing $b(\alpha)$. In particular all indices are finite and $`\sum_{j<t} b_j=\ln[B:I]`$.

Write $S$ for log support size, $\mathcal H$ for Shannon entropy in nats, $b$ for negative log collision probability and $`A_{\max}`$ for negative log largest atom.

**Theorem.** For each $`\mathcal D\in\{S,\mathcal H,b,A_{\max}\}`$ and every $0\le s\le t$,

~~~math
 \boxed{\displaystyle
         \mathcal D(X_s,R)=E_s+\sum_{j=s}^{t-1}\min(h_j,b_j)+o(dJ).}   \tag{3}
~~~

The errors are uniform over the ideals, even if their indices grow arbitrarily fast. This includes $`\mathcal D(X_s)=E_s+o(dJ)`$ by taking $I=B$. For

~~~math
         \Lambda_s=\sum_{j=0}^{s-1}(h_j-b_j)_+
~~~

we have

~~~math
   \mathcal H(X_s\mid R)=\Lambda_s+o(dJ),\qquad
   \max_{\psi}\Pr\{\psi(R)=X_s\}=\exp(-\Lambda_s+o(dJ)).               \tag{4}
~~~

Moreover for fixed $`\epsilon>0`$ and $1\le s\le t$, for all sufficiently large inputs,

~~~math
 \begin{aligned}
      b_{s-1}\ge h_{s-1}+\epsilon dJ
        &\quad\Longrightarrow\quad R\text{ determines }X_s
                                        \text{ on every word},
      \\ b_{s-1}\le h_{s-1}-\epsilon dJ
        &\quad\Longrightarrow\quad
         \max_{\psi}\Pr\{\psi(R)=X_s\}\le e^{-(\epsilon-o(1))dJ}.
 \end{aligned}                                                       \tag{5}
~~~

No exact decoding claim is made in the transition window.

## The common quotient

Take any $F\in B$ coprime to $P$ over $\mathbb Q$, possibly a nonzero integer. Put

~~~math
    I=(P^t,F),\qquad U_F=f\bmod I,\qquad
    B_F=\ln|\mathrm{Res}(P,F)|.
~~~

Then

~~~math
            I_j=F(\alpha)A,\quad b_j=B_F\quad(0\le j\lt t),
            \qquad [B:I]=\exp(tB_F).                                \tag{6}
~~~

In fact $P^j b=P^t a+Fv$ implies $P^j\mid v$ by coprimality and monic division. Cancel $P^j$ and evaluate at $\alpha$. Conversely every multiple of $F$ works. The index in $A$ is the absolute determinant of multiplication by $F(\alpha)$, equal to the absolute resultant. This also proves finite index in $B$ by the successive quotients above.

Thus (5) tests exact reconstruction of $`X_s`$ from the **full common quotient** at $`B_F/(dJ)=c+s-1/2`$, including $s=1$ and $s=t$. It applies without restrictions on exceptional primes or repeated factors in $F$. For example coefficientwise reduction of $`X_t`$ modulo an integer $M\ge2$ uses $`B_M=d\ln M`$.

Each of $`X_t`$ and $f\bmod F$ determines $`U_F`$. Consequently for Shannon mutual information,

~~~math
  \mathop{\mathrm{I}}(X_s; f\bmod F)
       \ge \mathop{\mathrm{I}}(X_s;U_F)
       =\sum_{j\lt s}\min(h_j,B_F)+o(dJ).                               \tag{7}
~~~

In particular any independent upper estimate on the left falling short of the displayed main term by a fixed multiple of $dJ$ would exclude (1) for the proposed family. The converse in (5) concerns $`U_F`$. A full reading modulo $F$ may carry additional information about $`X_s`$.

## The cost of one more reading in a fiber

For each $`0\le j<t`$ and each possible pair $`(X_j,R)`$ we have

~~~math
      \ln\#\{X_{j+1}\text{ over that pair}\}
                           \le (h_j-b_j)_++o(dJ).                    \tag{8}
~~~

To prove this, write $`z_i`$ for the $d$ conjugates of $\alpha$. By the [simultaneous conjugate bound (4)](../2026-12-21/the-cofactor-at-the-first-reversal-failure.md#a-simultaneous-bound-on-the-conjugates-of-a-signed-word), there are positive scales $`a_i`$ such that for every real polynomial $w$ of degree less than $n$ with coefficients in $[-1,1]$,

~~~math
       \sum_i\frac{|w(z_i)|}{a_i}\le d,\qquad
       \sum_i\ln a_i\le nH+\tfrac12dJ+O(d\ln\ln(3d)+d\ln(1+n/d)).
~~~

The signed word result extends to the full real cube by convexity. The error is $o(dJ)$ by (1). For the Hasse derivative $`f^{[j]}(T)=[u^j]f(T+u)`$, use scales $`a_{i,j}=n^j a_i`$ since its coefficients have magnitude at most $n^j$. The same applies to the derivative of the difference of two words. We have

~~~math
               \sum_i\ln a_{i,j}\le h_j+o(dJ).
~~~

For two words $f,g$ in a given fiber write $f-g=P^j w$. If their $`X_{j+1}`$ differ, then $`0\ne w(\alpha)\in I_j`$. The principal ideal generated by $w(\alpha)$ is contained in $`I_j`$, so its absolute norm is at least $`e^{b_j}`$. Moreover

~~~math
     (f-g)^{[j]}(\alpha)=P'(\alpha)^j w(\alpha)
~~~

has at least as large an absolute norm since $P'(\alpha)$ is a nonzero algebraic integer. The arithmetic-geometric mean inequality also bounds this norm from above by $`\prod_i a_{i,j}`$. Thus $`b_j\ge h_j+\epsilon dJ`$ precludes two different readings for all sufficiently large inputs. Monotonicity of the $`b_j`$ and $`h_j`$ proves the first implication of (5) by induction.

For the count, take one word per distinct $`X_{j+1}`$ in this fiber. Their derivative vectors lie in the radius $d$ ball of the norm $`\sum_i |y_i|/a_{i,j}`$ on the real embedding space of dimension $d$, counting both coordinates of each complex conjugate pair. By the same norm lower bound and arithmetic-geometric mean their mutual distances are at least

~~~math
                    d\left(e^{b_j}/\prod_i a_{i,j}\right)^{1/d}.
~~~

Compare the volumes of disjoint balls of half this radius with that of their enclosing ball. The log count is at most

~~~math
    d\ln\left(1+2\exp\left((\sum_i\ln a_{i,j}-b_j)/d\right)\right)
      \le d\ln 3+\left(\sum_i\ln a_{i,j}-b_j\right)_+ ,
~~~

which proves (8). In particular taking $I=B$ gives $`S(X_s)\le E_s+o(dJ)`$ for every $s$.

## The largest atom before reduction

We prove

~~~math
                    A_{\max}(X_t)\ge E_t-o(dJ).                     \tag{9}
~~~

The [joint reading argument](joint-readings-and-fixed-powers-at-the-leading-rate.md) treated distinct factors at lengths with $dJ=o(nH)$. Here the factor repeats and $nH$ is comparable to $dJ$. We give the details needed for these two changes.

### Controlling the extra factors

For a monic integral unit polynomial $Q$ put $`d_Q=\deg Q`$, $`H_Q=\ln M(Q)`$ and let $`E_Q(w)`$ be the log covolume of its first $w$ coefficient shifts less $`wH_Q`$, distinguished by the polynomial subscript from the numerical $`E_s`$. By (8),

~~~math
                 b(X_t)/n\le S(X_t)/n=O(H).
~~~

Use the [ordinary comparison (1)](../2026-12-21/a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-ordinary-cost-and-the-cost-of-higher-derivatives) and its [peak estimate (9)](../2026-12-21/a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#retaining-the-initial-bits-in-fourier-inversion) with the monic polynomial $P^t$. They supply a monic integral unit multiple $G$ of $P^t$ of degree $`D<n`$ such that

~~~math
 \begin{aligned}
    H_G&=O(H),\qquad DL\ll E_G(n-D)\ll dJ,
    \\ A_{\max}(X_t)&\ge nH_G+E_G(n-D)-o(dJ).
 \end{aligned}                                                       \tag{10}
~~~

Indeed $`\ln(n/b(X_t))\ge 3L-O(1)`$ and the exponential error $`nH_G\exp(-c'/H_G)`$ tends to zero for every fixed $`c'>0`$. In particular $D\ll dJ/L=o(dJ)$ and $\ln(n/D)\gg L$.

Write $`G=P^t C\prod_i Q_i`$ with $C$ cyclotomic, allowing repetitions, and $`Q_i`$ nontorsion irreducible factors counted with multiplicity. Their number is bounded since each costs at least $(1-o(1))H$ by the degree bound cited at (1), using $`\deg Q_i\le n`$ and $\ln n\sim J$. Bounded degree with log measure tending to zero is impossible by finiteness at bounded degree and measure and the root of unity criterion.

In fact $`d_{Q_i}=O(d)`$. By [cube packing (5)](joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities) and (10),

~~~math
     S(f\bmod Q_i)\le S(f\bmod G)
       \le nH_G+E_G(n-D)+O(D\ln(2n/D))=O(dJ).
~~~

Here $D\ln(2n/D)=O(dJ)$ by monotonicity up to the bound $D\ll dJ/L$. The [fourth root bound (1)](../2026-12-21/an-explicit-fourth-root-constant-at-every-degree.md) at degree $`a=d_{Q_i}`$ gives

~~~math
             a^{3/4}n^{1/4}\ln(n/a)^{3/4}\ll dJ .
~~~

Since $\ln(n/a)\gg L$ and $n\asymp dZ^4L$, this proves the claim.

### Cancellation at the shorter width

Set $v=\lfloor n/(t+1)\rfloor$. Use [the density and resultant formulas (4), (6), (7)](joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities). In their notation $`\mu_Q`$ is the sum of the Poisson measures at the folded roots, $\mathcal B$ pairs measures with kernel $`-\ln|2\sin\pi x|`$ on the circle in turns, and $`\|u\|^2=\mathcal B(u,u)`$. At width $v$ the optimizer $`\nu_Q`$ has mass $`d_Q`$, lies between zero and $`v+d_Q`$, and satisfies

~~~math
 \begin{aligned}
 \mathcal L_Q(v)
    &=\mathcal B(\mu_Q,\nu_Q)-\tfrac12\|\nu_Q\|^2
      =v\delta_Q+\tfrac12\|\nu_Q\|^2,\qquad \delta_Q\ge0,
 \\ E_Q(v)&\le\mathcal L_Q(v)\le E_Q(v)+d_Q/2,\qquad
    (-\ln|2\sin\pi\cdot|)*(\mu_Q-\nu_Q)\ge-\delta_Q .
 \end{aligned}
~~~

The value $`\mathcal L_Q(v)`$ is the maximum over densities with this mass and cap. Put $`\nu=\nu_P`$. The squarefree Vandermonde bound (4) there gives $`\mathcal L_P(v)\le (1+o(1))dJ/2`$. To get the required error in the prime sum use [the saturated interval gain (6)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals),

~~~math
         v\delta_P\ll\|\nu\|^2/\ln(v/d)\ll dJ/L,\qquad
                             \delta_P=o(H).                         \tag{11}
~~~

For roots on the unit circle the estimate passes to the [weak limit in (2)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) since both the maximizing value and the energy converge, hence so does their difference $`v\delta_P`$ with the energy weighted by $1/2$.

Let $`P_a`$ be the polynomial on the $`a`$th powers of the roots of $P$ and $`\rho_a`$ the pushforward of $\nu$ by multiplication by $a$ on the circle. Reducedness gives irreducibility, degree $d$ and log measure $aH$ for $`P_a`$. For $a=1$ or a prime at most $Y$, the [pushforward test (8) and its bounds](joint-readings-and-fixed-powers-at-the-leading-rate.md#cancellation-at-the-optimal-density) give, uniformly for $`a>b`$ from this list,

~~~math
 \begin{aligned}
           \|\rho_a\|^2&\le (1+o(1))dJ,
     \\ \mathcal B(\rho_a,\rho_b)
         &\le d(a+b)(H+\delta_P)-d\mathbf1_{b=1}\ln a .
 \end{aligned}
~~~

Indeed the pushed potential has lower bound $`-a\delta_P`$ and $YH=o(1)$. For $b=1$ the extra term comes from $`P_a\equiv P\bmod a`$ by Frobenius.

Use primes $\sqrt Y\le p\le Y$ with $`u_p=3(1-p/Y)/(2Z)`$ and put $`T_0=\nu+\sum_p u_p\rho_p`$. The prime number theorem gives

~~~math
   U=\sum_p u_p\sim Z/2,\quad W=\sum_p p u_p\sim 2Z^3L/9,\quad
            \sum_p u_p^2\sim1/2,\quad \sum_p u_p\ln p\sim J .
~~~

Expanding the square and using (11),

~~~math
 \begin{aligned}
     \|T_0\|^2+dJ-\|\nu\|^2
       &\le dJ(1+\sum_p u_p^2+o(1))
          +2d(H+\delta_P)(1+U)(1+W)-2d\sum_p u_p\ln p
       \\ &=(3/2+1/2-2+o(1))dJ .
 \end{aligned}
~~~

Thus $`\|T_0\|^2=o(dJ)`$ and $`\mathcal L_P(v)\sim dJ/2`$.

Each $`Q_i`$ is coprime to every $`P_p`$ in this sum since $`H_{Q_i}=O(H)`$ and $p\to\infty$. Its degree bound and the squarefree Vandermonde estimate imply $`\mathcal L_{Q_i}(v)=O(dJ)`$ and $`\delta_{Q_i}=O(H)`$. By the potential bound and Cauchy–Schwarz,

~~~math
      \mathcal B(T_0,\mu_{Q_i})
       \ge-\|T_0\|\|\nu_{Q_i}\|-d(1+U)\delta_{Q_i}
       \ge-o(dJ).
~~~

The pushed potential and the folded resultant bound (7) cited above also give

~~~math
      \sum_p u_p\mathcal B(\rho_p,\mu_{Q_i})
          \le d_{Q_i}W(H+\delta_P)+dU H_{Q_i}=o(dJ).
~~~

Subtracting gives $`\mathcal B(\nu,\mu_{Q_i})\ge-o(dJ)`$, even if $`Q_i=P`$.

### The cyclotomic part and the test for the whole multiple

We claim $`\mathcal B(\nu,\mu_C)\ge-o(dJ)`$. This is immediate for $C=1$. Otherwise put $a=\deg C$. Since $v\le n-D$ for large $d$, monotonicity of the excess gives $`\mathcal L_G(v)=O(dJ)`$ by (10). The [density comparison (3)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) applied to $`\mu_C=\mu_G-t\mu_P-\sum_i\mu_{Q_i}`$ gives $`\mathcal L_C(v)=O(dJ)`$. In detail, pair this identity with $`\nu_C`$. The left side is at least $`\mathcal L_C(v)`$ and the right side is $`O(\sqrt{\mathcal L_C(v)dJ}+dJ)`$.

Apply the [cyclotomic prime averaging proof (16)–(17)](joint-readings-and-fixed-powers-at-the-leading-rate.md#the-cyclotomic-terms) at $k=1$. We record the scale checks. For primes $J\le q\le2J$ and $`C=\prod_l\Phi_l^{m_l}`$ use $`C'_q=\prod_l\Phi_l^{m_{ql}}`$. Then

~~~math
  C(T)\mid C(T^q)C'_q(T^q),\qquad
           d_{C'_q}\le a/(q-1),\qquad
                   \mathcal L_{C'_q}(v)\ll dJ/q .
~~~

The last bound follows as in (17) there from $`(q-2)E_{C'_q}(v)\le E_C(2qv)`$ and width comparison, since $\ln(v/a)\gg L$ and $\ln q=O(L)$. The quotient in the divisibility has degree $O(qa)$ and is cyclotomic. Pairing it with $\nu$ costs at most $`O(qa(H+\delta_P))=o(dJ)`$ by $a\ll dJ/L$ and (1). Hence

~~~math
         \mathcal B(\nu,\mu_C)\ge
         \mathcal B(\rho_q,\mu_C)+\mathcal B(\rho_q,\mu_{C'_q})-o(dJ).
~~~

Replace the second arguments by their optimizers at loss $O(d\cdot dJ/v)=o(dJ)$ using the potential bound. The last pairing then has magnitude $O(dJ/\sqrt q)$. For the first, average over the $m$ primes in this interval. All lie below $Y$ for large $d$, so the preceding diagonal and off-diagonal bounds give

~~~math
                 \|m^{-1}\sum_q\rho_q\|^2\ll dJ/m+dJH=o(dJ).
~~~

Cauchy–Schwarz with $`\|\nu_C\|^2=O(dJ)`$ proves the claim.

Finally test $`\mathcal L_G(n-D)`$ with $t\nu+(D-td)$, a density of mass $D$ and cap at most $tv+D\le n$ for large $d$. The constant has zero potential. All extra factors together contribute at least $-o(dJ)$, whence

~~~math
    E_G(n-D)\ge\mathcal L_G(n-D)-D/2
             \ge t^2\mathcal L_P(v)-o(dJ)=t^2dJ/2-o(dJ).
~~~

Substitute in (10) and use $`H_G\ge tH`$ to get (9).

## Combining the bounds

By (8), over each value of $`(X_s,R)`$ the number of possible $`X_t`$ is bounded by

~~~math
         \exp\left(\sum_{j=s}^{t-1}(h_j-b_j)_++o(dJ)\right).
~~~

Since $`X_t`$ determines the pair, (9) gives the lower bound in (3) for $`A_{\max}`$. Conversely, fixing $`X_u`$ for any $s\le u\le t$ fixes $`X_s`$ and restricts $R$ to a coset of the image of $P^u$ in $B/I$. Its size follows from (2). Therefore

~~~math
       S(X_s,R)\le E_u+\sum_{j=u}^{t-1} b_j+o(dJ).
~~~

Taking the minimum over $u$ gives the right side of (3) because the increasing $`h_j`$ and decreasing $`b_j`$ cross at most once. Now use $`A_{\max}\le b\le\mathcal H\le S`$.

Subtract the formula for $\mathcal H(R)$ to get the conditional entropy in (4). For any guessing rule, its success probability is at most $`\exp(S(R)-A_{\max}(X_s,R))`$ by summing one joint atom per observed value. This gives the upper bound in (4). For the reverse, (8) with the first $s$ levels bounds each conditional support size by $`\exp(\Lambda_s+o(dJ))`$. Take the largest conditional atom at each value. This proves (4) and completes (5).

## Simultaneous tests at powers of primes

Use the same $`P_p`$ as above. There is one set $\mathcal G$ of odd primes in $[\sqrt Y,Y]$ containing all but $o(\pi(Y))$ primes up to $Y$ with the following property. Choose **any** precisions $`0\le e_p\le t`$ on $\mathcal G$. Observe

~~~math
    R=\left(f\bmod (P_p,p^{e_p})\right)_{e_p>0},\qquad
    L_j=\sum_{e_p>j}\ln p .
~~~

In (3)–(5) one can replace $`b_j`$ by $`dL_j`$ uniformly. In particular

~~~math
 \boxed{\displaystyle
     \mathcal D(R)=\sum_{j=0}^{t-1}\min(h_j,dL_j)+o(dJ),\qquad
     \mathcal H(X_s\mid R)=\sum_{j=0}^{s-1}(h_j-dL_j)_++o(dJ).}        \tag{12}
~~~

For primes in a fixed interval $[\lambda Y,Y]$ with $`0<\lambda<1`$, each has $\ln p\sim2L$ uniformly. If $k$ of these primes are observed to at least precision $s$ and no others at that precision, the threshold in (5) is $k/Z=(c+s-1/2)/2$ up to a vanishing error. The test is simultaneous over all subsets. At precision one alone the same conclusions for $R$ and $`X_1`$ hold for arbitrary primes by $`P_p\equiv P\bmod p`$.

To prove the assertion let

~~~math
     B_p=(P-P_p)/p\in B,\qquad
     r_p=\ln|\mathrm{Res}(P,P_p)|-d\ln p
                     =\ln|N_{\mathbb Q(\alpha)/\mathbb Q}B_p(\alpha)|.
~~~

The [mean resultant estimate (3)](rotations-and-prime-exponents-at-the-leading-rate.md#uniform-estimates) with $a=b=m=1$ gives $`\sum_{p\le Y,\ p\ {\rm odd}}r_p=o(dL\pi(Y))`$. All $`r_p`$ are nonnegative. Discard primes below $\sqrt Y$ and, by Markov's inequality with a slowly vanishing tolerance, a further $o(\pi(Y))$ primes so that $`r_p=o(d\ln p)`$ uniformly on the remaining $\mathcal G$.

Use $`I=\bigcap_{e_p>0}(P_p,p^{e_p})`$, taking $I=B$ for the empty list. Distinct ideals in the list are comaximal and each contains $P^t$ by $`P=P_p+pB_p`$. Thus $R$ is the quotient reading in (2) by the Chinese remainder theorem. We have

~~~math
               dL_j-j\sum_{e_p>j}r_p\le b_j\le dL_j+\binom{t}{2}\sum_{e_p>j}r_p .  \tag{13}
~~~

For the lower bound, if $P^j w\in I$ and $`e_p>j`$, then $`B_p^j w=0`$ modulo $(P,p)$, since the quotient by $`P_p`$ is free over $\mathbb Z$ and $`P_p\equiv P\bmod p`$. Multiplication by $`B_p(\alpha)^j`$ on $A$ has absolute determinant $`\exp(jr_p)`$. Its rank modulo $p$ is at least $`d-jr_p/\ln p`$ by the Smith normal form. The independent conditions on $w(\alpha)$ from the different primes thus give the lower bound by the Chinese remainder theorem.

For each active $p$ write $`b_{j,p}`$ for the log size of the $`j`$th successive quotient of images of $P^j$ in $`B/(P_p,p^{e_p})`$. Then $`b_{j,p}=0`$ for $`j\ge e_p`$ and $`\sum_{j<e_p}b_{j,p}=d e_p\ln p`$. The same rank argument gives $`b_{j,p}\ge d\ln p-jr_p`$ for $`j<e_p`$. Subtract all the other lower bounds to obtain $`b_{j,p}\le d\ln p+\binom{e_p}{2}r_p`$ for $`j<e_p`$. Sum over active primes.

Thus $`b_j=(1+o(1))dL_j`$ uniformly, with equality at zero. Since $`h_j=O(dJ)`$, truncating by $`h_j`$ gives absolute error $o(dJ)$ even for arbitrarily large $`L_j/J`$. The fixed margins in (5) absorb the same relative error. This proves (12) and its decoding statements.

### Comparing the two observations directly

For $\mathcal S\subseteq\mathcal G$, take $`e_p=t`$ on $\mathcal S$ and zero elsewhere, and $`F=\prod_{p\in\mathcal S}P_p`$. The common quotient $B/(P^t,F)$ surjects onto the product of the prime-power rings just tested. The log size of the kernel is exactly

~~~math
         tB_F-td\sum_{p\in\mathcal S}\ln p
                      =t\sum_{p\in\mathcal S}r_p .
~~~

This is $o(dJ)$ when $`\sum_{p\in\mathcal S}\ln p=O(J)`$. For larger weights with $`\sum_{p\in\mathcal S}\ln p\ge(c_1+t+1)J`$, both observations already recover $`X_t`$ on every word by (5) and are determined by it. Thus using the full common quotient preserves the leading costs and the threshold even when the prime-power reductions drop part of the ring. A violation of these costs would exclude the leading case (1). The estimates alone do not establish such a violation.
