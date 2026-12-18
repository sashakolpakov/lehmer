# Two angular cutoffs for the correlations between distinct powers

The correlation between the original moments and those of $\alpha^p$ for a prime $p$ can be forced at a short cutoff. In the same Cauchy–Schwarz inequality we can pay for interactions **between different primes** at a much longer cutoff. This gives a logarithmic gain for the angular energy below the degree. Sorting rotated sets in the quadratic form handles every degree drop.

## The bound below the degree

Let $Q$ be the minimal polynomial of a nontorsion algebraic unit $\alpha$. Write
~~~math
 d=\deg Q,\qquad H=\ln M(Q),\qquad L=\ln(1/H),
 \qquad \rho=\tfrac12\ln d+H-\frac{\ln|\mathrm{disc}(Q)|}{2d}.
~~~
Assume $H$ is sufficiently small and positive. Fold a root $z$ to $x_z=z$ for $|z|\le1$ and to $x_z=1/\bar z$ otherwise. For any monic polynomial $F$ put
~~~math
 s_n(F)=\sum_{F(z)=0}\bar x_z^{\,n},\quad s_n=s_n(Q),\qquad
 E(K)=\frac1d\sum_{1\le n\le K}\frac{|s_n|^2}{n}.
~~~
The sums over roots include multiplicity.

**Theorem.** There is an absolute constant $C$ such that for every integer $K\ge CdH^{1/3}$,
~~~math
 \boxed{\displaystyle
 E(K)\gg H^{-1/3}
       \min\left\{L,\ 1+\ln\frac{K}{CdH^{1/3}}\right\},
 \qquad \rho\gg H^{-1/3}L.}                                            \tag{1}
~~~
There is no condition on ratios of conjugates. For every fixed $0<\eta\le1/3$ the bound gives $E(K)\gg_\eta H^{-1/3}L$ already at $K=\lceil dH^{1/3-\eta}\rceil$. In particular at $K=\lceil d/L\rceil$ the full factor $L$ is gained over the $H^{-1/3}$ estimate from the [shorter angular cutoff](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#a-necessary-signal-below-the-degree).

For units with no torsion ratios between distinct conjugates we also show how the **negative correlations themselves** survive deletion of small sets of frequency patterns when the energy has order $H^{-1/3}L$. A conflicting upper bound $E(\lceil d/L\rceil)=o(H^{-1/3}L)$ would suffice for a positive gap. We do not prove such an upper bound.

## The quadratic form at one cutoff

Use the [finite Fourier minorant (3)](rotated-self-resultants-and-the-small-prime-divisors-of-angular-frequencies.md#a-finite-fourier-minorant-with-nonnegative-coefficients) with weights
~~~math
 w_n(T)=n\int_0^1\frac{r^{n-1}-r^{2T-n-1}}{(1+r^T)^2}\,dr
                        \quad (1\le n\lt T),
 \qquad w_n(T)=0\quad(n\ge T).
~~~
They lie in $[0,1]$, increase weakly with $T$, and satisfy $w_{mn}(mT)=w_n(T)$ by substitution. Write $v_T(F)$ for the complex vector with coordinates
~~~math
                   \sqrt{\frac{w_n(T)}{dn}}\,s_n(F)
~~~
and take the real part of the Hermitian pairing throughout. The normalization $d$ is fixed even when $\deg F$ changes. Put
~~~math
 A(T)=\|v_T(Q)\|^2,\qquad
 A_m(T)=\frac1d\sum_{n\ge1}\frac{w_n(T)|s_{mn}|^2}{n}.
~~~
If $F,G$ are coprime monic polynomials, with $D_F=\deg F$ and $H_F=\ln M(F)$ and likewise for $G$, the minorant gives
~~~math
 \langle v_T(F),v_T(G)\rangle
  \le \frac{D_F H_G+D_G H_F-\ln|\mathrm{Res}(F,G)|}{d}
                      +\frac{D_F D_G\ln2}{dT}.                         \tag{2}
~~~
Indeed apply it at $\bar x_z x_y$ for each pair of roots using
$|z-y|\le\max(1,|z|)\max(1,|y|)|1-\bar x_z x_y|$.
For $Q$ paired with itself take the distinct ordered pairs in this argument. The product of distances is $|\mathrm{disc}(Q)|$. Each omitted diagonal contributes at most $\sum_{n<T}1/n$ before division by $d$. Consequently
~~~math
                    A(T)\le 2\rho+\ln(T/d)+O(1+d/T).                    \tag{3}
~~~

## A bound for the diagonal terms even when powers merge

For $m\ge1$ let $P_m$ be the minimal polynomial of $\alpha^m$, and set $e_m=d/\deg P_m$. We claim
~~~math
         A_m(T)\le e_m A(mT)
                  +(m-e_m)\left(2H+\frac{d\ln2}{mT}\right).           \tag{4}
~~~
For $e_m=1$ this also follows from summing the twist inequalities over divisors of $m$. To handle overlap, use the [sorting procedure on rotations](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) in the present quadratic form.

At the fixed cutoff $R=mT$ define
~~~math
                J(F)=\|v_R(F)\|^2
                     -\frac{2D_F H_F}{d}-\frac{D_F^2\ln2}{dR}.
~~~
Compare two monic polynomials $F,G$ with algebraic integer coefficients and replace them by the monic lcm $B$ and gcd $D$. The difference
$J(B)+J(D)-J(F)-J(G)$ is at most
$-2\ln|\mathrm{Res}(F/D,G/D)|/d$. Indeed the quadratic part changes by twice the pairing of $F/D$ and $G/D$, and the degree and measure terms cancel the corresponding terms of (2). Over the embeddings of a common normal number field the difference has nonpositive average by the norm of the nonzero algebraic integer resultant.

Start with the $m$ monic rotations of $Q$ by the $`m`$th roots of unity. Apply a fixed sorting sequence of lcm and gcd comparisons to the multiplicity of every root simultaneously. The inputs have the same $J$ at every embedding. Each root of $P_m(X^m)$ occurs in exactly $e_m$ inputs, by counting the conjugates in the fiber of its $`m`$th power. The output consists of $e_m$ copies of $B=P_m(X^m)$ and the remaining entries one. Thus $e_m J(B)\le m J(Q)$. Now
~~~math
       D_B=md/e_m,\quad H_B=mH/e_m,\quad
       s_j(B)=(m/e_m)1_{m\mid j}s_j,\qquad
       \|v_{mT}(B)\|^2=(m/e_m^2)A_m(T).
~~~
Substituting gives (4).

## The forced correlations

First assume $Q$ has no expression $Q_0(X^a)$ with $a>1$. Let $p$ be an odd prime and $e=e_p$. Use
~~~math
 (U_p,h_p)=
 \begin{cases}
   (P_p,1)&e=1,
   \\ (P_{p^2}(X^p),p/e)&e>1 .
 \end{cases}
~~~
By the [prime square lemma (3)](a-degree-uniform-power-bound-on-the-largest-binary-atom.md#a-degree-drop-at-an-odd-prime), in the second case $e<p$ and $\mathbb Q(\alpha^{p^2})=\mathbb Q(\alpha^p)$. Hence in both cases
~~~math
   \deg U_p=h_p d,\qquad \ln M(U_p)=h_p pH,\qquad
   \ln|\mathrm{Res}(Q,U_p)|\ge h_p d\ln p .                            \tag{5}
~~~
The $U_p$ are pairwise coprime and coprime to $Q$. All their roots are conjugates of $\alpha^p$ times roots of unity and have absolute logarithmic Weil height $pH/d$, distinct for distinct primes.

For clarity, when $e=1$ Frobenius gives $P_p\equiv Q\bmod p$, proving the last assertion of (5) by taking norms. When $e>1$, write $B=\mathbb Q(\alpha^p)$. The relative norm of $\alpha$ has $`p`$th power $(\alpha^p)^e$. Since $(p,e)=1$, Bézout gives a $`p`$th root of $\alpha^p$ in $B$. It differs from $\alpha$, so $\mathbb Q(\alpha)$ contains a primitive $`p`$th root of unity. For each irreducible factor $F$ of $U_p$ choose a root $y$ with $y^p=\alpha^{p^2}$ by conjugation. Then
$B\subseteq\mathbb Q(y)\subseteq\mathbb Q(\alpha)$, so $\deg F\le d$. Raising all roots to their $`p`$th powers and reducing modulo $p$ gives
~~~math
          F\equiv P_{p^2}^{\deg F/[B:\mathbb Q]},\qquad
          Q\equiv P_{p^2}^{e}\pmod p.
~~~
For the second congruence raise the roots twice. Thus $F$ divides $Q$ modulo $p$ and $Q(y)\in p\mathbb Z[y]$. Taking norms and multiplying over all factors proves (5).

Take
~~~math
       k=\max(4,\lceil 16d/L\rceil),\qquad T=\lceil d/H\rceil,
       \qquad H^{-1/2}\le X\le H^{-4/5}.
~~~
Use all primes $p\in[X,4X]$, numbering $s\asymp X/L$ by the [elementary prime estimates](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). Define vectors at the **long** cutoff by
~~~math
  u_p=v_T(U_p)/h_p,\qquad
  z_n=\frac{w_n(k)}{\sqrt{dn\, w_n(T)}}s_n\quad(1\le n\lt k),
                 \qquad z_n=0\quad(n\ge k).
~~~
Monotonicity gives $`\|z\|^2\le A(k)`$. By construction $\langle z,u_p\rangle$ uses exactly the **short** cutoff in (2). Equations (2) and (5) give
~~~math
 \begin{aligned}
   \langle z,u_p\rangle
       &\le (1+p)H+d\ln2/k-\ln p\le -L/3,
   \\ \langle u_p,u_q\rangle
       &\le (p+q)H+d\ln2/T\ll XH\qquad(p\ne q).
 \end{aligned}                                                        \tag{6}
~~~
Thus the truncation cost of order $L$ occurs only in the forced negative correlations. At $e_p=1$ the first pairing is precisely
$\sum_n w_n(k)\mathop{\rm Re}(s_n\overline{s_{pn}})/(dn)$.

For the diagonal, when $e_p=1$, (4) gives
$`\|u_p\|^2=A_p(T)\le A(pT)+O(XH)`$.
When $e_p>1$ the moments of $U_p$ divided by $h_p$ are $1_{p\mid n}s_{pn}$, so
~~~math
     \|u_p\|^2=\frac1p A_{p^2}(T/p)
             \le \frac{e_p}{p} A(pT)+O(XH).                            \tag{7}
~~~
Here $T/p$ need not be integral. Equivalently use (4) with $m=p^2$ and final cutoff $m(T/p)=pT$ integral. The proof of (4) uses the minorant only at that final cutoff. The formula for the weights and the scaling identity make sense for all positive real cutoffs.

Put $R=\lceil4XT\rceil$. Sum (6), use Cauchy–Schwarz for $z$ and $\sum_p u_p$, and apply (7). The result is
~~~math
 \boxed{\displaystyle
       X L\ll A(k)\left(A(R)+\frac{X^2H}{L}\right).}                    \tag{8}
~~~
Indeed $s^2L^2\ll A(k)(s A(R)+s^2 XH)$ and $s\asymp X/L$. No degree-dependent error remains in the off-diagonal cost.

Take $X=H^{-2/3}L$ in (8), within the allowed interval. Put $W=H^{-1/3}L$. Then $XL=W^2$ and $X^2 H/L=W$. Since $A(k)\le A(R)$, we get
~~~math
           W^2\ll A(k)(A(R)+W),\qquad A(R)\gg W.                       \tag{9}
~~~
Here $\ln(R/d)=O(L)$. By (3) we have $\rho\gg W$, hence $\ln d\gg W$ since the discriminant is a nonzero integer. This yields the needed degree bound before we choose the averaging scales.

## Averaging across cutoffs below the degree

Put $h_0=\lceil c d H^{1/3}\rceil$ with $c$ a sufficiently large absolute constant to be fixed. We have $h_0\sim c dH^{1/3}$ by the degree bound. For $h_0\le K\le d$ write $\tau=1+\ln(K/h_0)$. We claim
~~~math
              A(R)\ll\frac{L}{\tau}\big(E(K)+d/h_0\big).              \tag{10}
~~~
Let $\mu$ be the sum of the Poisson measures of the folded roots, taking a point mass for each root on the unit circle. Then $b_n=|s_n|^2$ for $n>0$, extended by $b_{-n}=b_n$ and $b_0=d^2$, is the Fourier sequence of the positive measure $`\mu*\tilde\mu`$, where the tilde denotes reflection. For every integer $m$ and $h\ge1$, positivity of the Fejér kernel gives
~~~math
 \sum_{|n|\lt h}(1-|n|/h)b_{m+n}
              \le\sum_{|n|\lt h}(1-|n|/h)b_n .
~~~
Indeed the shift inserts a character in the integral against that nonnegative kernel. Put $B_h=(dh)^{-1}\sum_{|n|<h}b_n$. Every interval of $h$ consecutive integers has sum at most $2dhB_h$, by centering the shifted kernel on that interval. Therefore every block $M<n\le2M$ with $M\ge K\ge h$ contributes $O(B_h)$ to $E(2M)-E(M)$.

For $h=h_0,2h_0,4h_0,\ldots$ through $K$, summing the $B_h$ costs $O(d/h_0+E(K))$ by the geometric sum of the coefficients of each $b_n$. There are $\asymp\tau$ choices, so some $h$ gives this bound divided by $\tau$. Sum the dyadic blocks above $K$ through $R$. Since $\ln(R/K)=O(L)$ and $1\le\tau\ll L$, this proves (10) with an absolute constant.

By (9) and (10),
~~~math
               E(K)+H^{-1/3}/c \gg H^{-1/3}\tau .
~~~
Taking $c$ large enough absorbs the second term even for $\tau=1$. This proves (1) for $h_0\le K\le d$ after increasing $C$, and monotonicity gives the bound above $d$. In particular $\tau\asymp L$ at $K=\lfloor k/2\rfloor$. Since $w_n(k)\ge1/8$ for $n\le k/2$, (10) there gives
~~~math
              W\ll A(R)\ll A(k)\le A(R).                             \tag{11}
~~~
Thus the long cutoff used to pay for the off-diagonal correlations costs only a constant multiple of the energy at the short cutoff.

## Restoring compositions and restricting the frequency indices

For general $Q$, take $a$ maximal with $Q(X)=Q_0(X^a)$. The minimal polynomial $Q_0$ of $\alpha^a$ has the same $H$, degree $d/a$ and the same $\rho$. The latter follows from
$|\mathrm{disc}(Q)|=a^d|\mathrm{disc}(Q_0)|^a$ by taking the product of the derivatives. The moments vanish off multiples of $a$, and $s_{aj}=a s_j(Q_0)$. Hence $E_Q(K)=E_{Q_0}(\lfloor K/a\rfloor)$. Since $\ln(d/a)\gg W$ by the preceding argument, increasing the absolute $C$ absorbs the rounding and proves (1) in full.

If no two distinct conjugates have torsion ratio, let $0<\eta\le1/3$ be fixed and $K\ge dH^{1/3-\eta}$. The bound $E(K)\gg_\eta W$ still holds after deleting frequencies from any family of small-prime divisor patterns of ordinary probability at most $1/4$. More precisely, write
~~~math
      Y=H^{-\eta/(200\ln L)},\qquad
      D_Y(n)=\{p\le Y:p\text{ prime},\ p\mid n\}.
~~~
Ordinary probability $\mathbb P_0$ means the law under independent inclusion with probabilities $1/p$. Applying (1) at $\lfloor K/2\rfloor$ gives $A(K)\gg_\eta W$. In particular $(2H+d\ln2/K)/A(K)\ll_\eta H^\eta$. By the [divisor comparison (7)–(8)](rotated-self-resultants-and-the-small-prime-divisors-of-angular-frequencies.md#arbitrary-events-on-the-set-of-small-prime-divisors), any family $\mathcal B$ satisfies
~~~math
 \frac1d\sum_{\substack{1\le n\lt K\\ D_Y(n)\in\mathcal B}}
           \frac{w_n(K)|s_n|^2}{n}
   \le A(K)\left((2+o(1))\mathbb P_0(\mathcal B)+O(L^{-10})\right).      \tag{12}
~~~
The proof there uses only the twist inequalities and the displayed ratio. A positive fraction of $A(K)$ survives, proving the assertion after dropping the weights.

## Negative correlations on the retained frequencies

Continue to assume no torsion ratios between distinct roots. Take $\eta=1/4$ in the definition of $Y$ and use the short cutoff $k=\lceil16d/L\rceil$. Write $\epsilon_{\mathcal B}=\mathbb P_0(\mathcal B)+L^{-10}$. Among the primes $p\in[X,4X]$ with $X=H^{-2/3}L$, the fraction that fail
~~~math
 \boxed{\displaystyle
 \frac1d\sum_{\substack{1\le n\lt k\\ D_Y(n)\notin\mathcal B}}
           \frac{w_n(k)\mathop{\rm Re}(s_n\overline{s_{pn}})}{n}
                         \le -L/4}                                    \tag{13}
~~~
is at most $O(\epsilon_{\mathcal B}(A(k)/W)^2)$. In particular if $A(k)=O(W)$, every event of ordinary probability $o(1)$ can be removed while retaining (13) at all but a vanishing fraction of the primes. This hypothesis follows from $\rho=O(W)$ by (3). Conversely, failure on a fixed positive fraction forces the stronger bound $A(k)\gg W/\sqrt{\epsilon_{\mathcal B}}$, with a constant depending on that fraction.

Indeed a pure composition would have torsion ratios, and here every $e_p=1$. Let $z_{\mathcal B}$ be $z$ restricted to the deleted coordinates. Since $k\ge dH^{1/3-1/4}$ for small $H$, (12) and monotonicity of the weights give $`\|z_{\mathcal B}\|^2\ll\epsilon_{\mathcal B} A(k)`$. For each exceptional prime, (6) implies $\langle z_{\mathcal B},u_p\rangle\le-L/12$. If the exceptional set $\mathcal P$ has size $t>0$, then by (6), (7), (11) and $t XH\le s XH\ll W$,
~~~math
  t^2 L^2\ll \|z_{\mathcal B}\|^2
                      \left\|\sum_{p\in\mathcal P} u_p\right\|^2
      \ll \epsilon_{\mathcal B} A(k)\big(t A(R)+t^2 XH\big)
      \ll \epsilon_{\mathcal B}\, t A(k)^2.
~~~
Divide by $t s L^2$ and use $s L^2\asymp W^2$ to prove the fraction bound.
