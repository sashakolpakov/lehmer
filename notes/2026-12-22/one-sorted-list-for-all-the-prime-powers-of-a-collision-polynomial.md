# One sorted list for all the prime powers of a collision polynomial

## A smaller degree cutoff

Let $\alpha$ be a nontorsion algebraic unit of degree $d$. In the lattice of integer relations on its first $n$ powers starting at one take the minimum $t$ of log covolume per rank over nonzero sublattices. Let $G$ be the primitive positive-leading gcd of the rows of the greatest-rank minimizer. As $t\to0$ the [first slope theorem](../2026-12-21/the-first-slope-on-an-arbitrary-set-of-active-positions.md#the-interval-theorem) makes $G$ monic with unit constant coefficient. Write

~~~math
     D=\deg G,\quad h=\ln M(G),\quad Y=n(t-h)>0,\quad \ell=\ln(1/t).
~~~

For a unit $\beta$ let $H(\beta)$ be the log Mahler measure of its minimal polynomial. Define

~~~math
 H_{\parallel}(\alpha)=
   \min\{H(\beta):\beta\in\mathbb Q(\alpha),
      \ \beta^a=\alpha^b\text{ for some integers }a,b\ge1\}.
~~~

All these numbers are nontorsion units of degree at most $d$. The minimum is positive since bounded degree and bounded measure bound the integer coefficients.

**Theorem.** With absolute implied constant,

~~~math
 \boxed{\displaystyle
   \frac{D\ell}{Y}
     \ll\frac{\ln(h/H_{\parallel}(\alpha))}{\ell^2}+o(1).}              \tag{1}
~~~

The degree counts all factors with multiplicity. The [previous estimate (1)](../2026-12-21/controlling-the-cyclotomic-degree-by-sorted-layers.md#the-entire-first-slope-gcd) uses the minimum over all units through degree $D$. Here even the minimum $`h_d`$ through degree $d$ suffices, since $`h_d\le H_{\parallel}(\alpha)`$. If $D\ell/Y$ stays above a positive constant, there is a unit in the original field with log measure at most $h\exp(-c\ell^2)$.

For independent fair binary digits let $u$ be minus log collision probability of their sum and $S$ the log number of sums. Then

~~~math
       \ln(t/H_{\parallel}(\alpha))=o(\ell^2)
            \quad\Longrightarrow\quad S\sim u\sim nt.                 \tag{2}
~~~

At an eligible prime the conclusion also holds when the condition is imposed on a unit giving the [exact first slope lift](../2026-12-21/the-full-mask-transition-at-the-original-width.md#comparing-the-first-slope-with-the-collision-count). Indeed $u\sim nt$ in both readings by that comparison. Under the hypothesis of (2), (1) gives $D=o(nt/\ell)$. The fitting shifts of $G$ have log covolume $nt+o(nt)$ by the first slope theorem and are relations in the given reading. The [projected cube bound (9)](recovering-the-ordinary-binary-count-from-the-angular-sum.md#what-the-binary-collision-count-detects) with these shifts gives $S\le nt+o(nt)+O(D\ln(en/D))=nt+o(nt)$, while $S\ge u$.

## A single list of all incoming powers

For monic unit polynomials $F$ put $`d_F=\deg F`$, $`H_F=\ln M(F)`$, and let $`E_F(w)`$ be the log volume of the first $w$ coefficient shifts minus $`wH_F`$. Use $`E_F=E_F(n)`$ and zero quantities for $F=1$. The [width estimates (2) and first slope test (3)](../2026-12-21/controlling-the-cyclotomic-degree-by-sorted-layers.md#two-operations-on-lists-of-polynomials) give

~~~math
 \begin{gathered}
  D\ell\ll Y,\quad E_G=Y+o(Y),\qquad
  d_F\ell\ll E_F,\quad E_F(\lfloor n/2\rfloor)\ge (1-O(1/\ell))E_F,
  \quad E_F(8n/t)\ll E_F\qquad(F\mid G),
  \\ E_F\ge Y-Dt\qquad(F\mid G,\ F(\alpha)=0).
 \end{gathered}                                                        \tag{3}
~~~

Round enlarged widths up. Take $m\asymp Q/\ell$ primes $q$ in $[Q,2Q)$ with $Q\asymp t^{-1/4}$. For each $q$ take an arbitrary divisor $`B_q`$ of $G$ satisfying uniformly

~~~math
      B_q(\alpha)=0,\qquad E_{B_q}\le Y+o(Y),\qquad
                       d_{B_q}\ge D-o(Y/\ell).                       \tag{4}
~~~

Taking the same $G$ every time is allowed.

For any family $`F_q\mid G`$ form the $q$ powered layers at its own prime. At $y\ne0$ these are the sorted multiplicities in $`F_q`$ of the $q$ solutions of $z^q=y$, largest first and including zeros. Now sort **all** these layers together by multiplicity at each $y$, writing the results as $`V_i(F)`$. They are integral by Galois invariance. Equivalently $`V_i(F)`$ takes the $`i`$th largest value in

~~~math
     \big\{\mathop{\mathrm{mult}}_z F_q : (q,z),\ z^q=y\big\}
~~~

with each pair counted separately. Set $w=2mn$. Then

~~~math
  \sum_i\big(E_{V_i(F)}(w)+d_{V_i(F)}\big)
     \ll \sum_q E_{F_q}+ mD + m^2DQt.                                 \tag{5}
~~~

Indeed the total degree is at most $mD$ and total log measure at most $2mQt$. Apply [sorting (4) and interleaving (5)](../2026-12-21/controlling-the-cyclotomic-degree-by-sorted-layers.md#two-operations-on-lists-of-polynomials) at common width $2w$. The output shift counts are at least $w$ and the input widths on $`F_q`$ at most $8Qw\le8n/t$ eventually. Now use (3). Here $mQt=o(1)$.

Apply (5) to $`B_q`$. By harmonic averaging we can choose

~~~math
 m^{1/5}\le j\le m^{1/3},\quad A=V_j(B),\qquad
      j(E_A(w)+d_A)\ll mY/\ell.                                       \tag{6}
~~~

Indeed the sum of $1/i$ over this range is comparable to $\ell$. We have $`d_A\le mD/j`$ and $`H_A\le2mQt/j`$ as well.

**Criterion.** If $A(\alpha^q)\ne0$ for a positive proportion of these primes, then

~~~math
                              D\ell=o(Y).                            \tag{7}
~~~

The implication applies along subsequences. No coprimality hypothesis on the $`B_q`$ is required.

## Splitting at the common rank

Sum over just the primes with $A(\alpha^q)\ne0$, numbering $k\gg m$. Keep the original $A,j,w,m$. Put

~~~math
 R_q=\gcd(B_q,A(T^q)),\qquad S_q=B_q/R_q,\qquad
                  Z_0=\sum_q E_{S_q}\ge k(Y-o(Y)).
~~~

The last bound follows from (3) since all $`S_q`$ contain the marked root. In the pooled list for $`S_q`$, at every $y$ fewer than $j$ entries are positive. In fact subtracting the multiplicity in $A$ and taking positive parts gives exactly the residual entries for the retained primes. Thus fewer than $j$ of the $`V_i(S)`$ are nonconstant, taking the omitted inputs to be one.

Moreover

~~~math
                    \sum_q d_{S_q}\ll j\sqrt m\,Y/\ell=o(mY/\ell).    \tag{8}
~~~

Every output divides the lcm of the first powered layers of $G$ over all the primes. Apply the [successive resultant estimate (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) at shift count $\lceil Y/t\rceil\le n$. The log volume is $O(Y)$ by (3) and monotonicity, since $Y/t\gg D\ell/t$. The smaller of this shift count divided by $Q$ and the degree of the lcm is $`O(\sqrt m\,Y/\ell)`$. The first quantity is larger by a factor tending to infinity, proving (8).

We next prove that the discarded $`R_q`$ also have total degree $o(mY/\ell)$. We use the [circle variational inequalities (11)–(12)](../2026-12-21/controlling-the-cyclotomic-degree-by-sorted-layers.md#averaging-the-nontorsion-tests). Write $`\mu_F`$ for the sum of Poisson probabilities at the folded roots, $`V(x)=-\ln|2\sin(\pi x)|`$ on the circle of length one, $\mathcal B$ for its pairing and $\mathcal E$ for the associated energy. At shift count $v$, a density $`\nu_F`$ of mass $`d_F`$ capped by $`v+d_F`$ maximizes

~~~math
      \mathcal B(\nu,\mu_F)-\tfrac12\mathcal E(\nu).
~~~

The maximum $`\mathcal L_F(v)`$ lies between $`E_F(v)`$ and $`E_F(v)+d_F/2`$, and $`V*\nu_F\le V*\mu_F+\delta_F`$ with $`\delta_F\le\mathcal L_F(v)/v`$. For a bounded positive density $\rho$ of mass $b$,

~~~math
  -\sqrt{2\mathcal E(\rho)\mathcal L_F(v)}-b\delta_F
  \le\mathcal B(\rho,\mu_F)
  \le\sqrt{2\mathcal E(\rho)\mathcal L_F(v)}+\|\rho\|_\infty\delta_F.    \tag{9}
~~~

Let $`\nu_q`$ optimize for $`S_q`$ at $v=\lfloor n/2\rfloor$, with error $`\delta_q\ll E_{S_q}/n`$. Let $\rho$ be the sum of the pushforwards of $`\nu_q`$ by multiplication by $q$ in turns. Its mass is at most $mD$ and its density at most $mn$ by averaging preimages. Since pushing the folded measures raises the roots to powers with summed multiplicities, the kernel identity $`\sum_{a=0}^{q-1}V((x+a)/q)=V(x)`$ gives

~~~math
      V*\rho\le \sum_i V*\mu_{V_i(S)}+\sum_q q\delta_q .
~~~

Integrate against $\rho$. By (5) and (3), the sum of the variational maxima at $w$ for $`V_i(S)`$ is $`O(Z_0)`$. Use the upper bound in (9), the number of outputs and Cauchy–Schwarz to get

~~~math
  \mathcal E(\rho)
      \ll\sqrt{jZ_0\mathcal E(\rho)}+Z_0+mDQZ_0/n
      \ll\sqrt{jZ_0\mathcal E(\rho)}+Z_0.
~~~

Thus $`\mathcal E(\rho)\ll j Z_0`$. By the lower bound in (9) at $A$ and (6),

~~~math
   \sum_q\mathcal B(\nu_q,\mu_{A(T^q)})
      =\mathcal B(\rho,\mu_A)
      \ge -O\left(\sqrt{Z_0mY/\ell}+\frac{mD}{w}\frac{mY}{j\ell}\right)
      \ge-o(Z_0).                                                     \tag{10}
~~~

In particular the factor $j$ in the energy cancels against the rank in (6).

The quotient $`A(T^q)/R_q`$ is coprime to $`S_q`$ even for multiple roots. Its degree is at most $`2Qd_A`$ and its log measure at most $`H_A`$. By the [folded resultant inequality](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) its pairings with $`\nu_q`$ summed over $q$ are bounded above by

~~~math
       mD H_A+2Qd_A\sum_q(t+\delta_q)
                \ll m^2DQt + mDQZ_0/n=o(Z_0).
~~~

Consequently (10) holds with $`\mu_{R_q}`$ in place of $`\mu_{A(T^q)}`$. Add to $`\nu_q`$ the optimizer for $`R_q`$ at $n-v$ to test $`\mathcal L_{B_q}(n)`$. Their caps and masses add correctly. The other cross term is bounded below by $`-d_{R_q}\delta_q`$ by the potential inequality. Summing and using (3) gives

~~~math
 k(Y+o(Y))\ge (1-O(1/\ell))\left(Z_0+\sum_q E_{R_q}\right)-o(Z_0).
~~~

As $`Z_0\ge k(Y-o(Y))`$, this first bounds $`Z_0=O(mY)`$ and then gives $`\sum_q E_{R_q}=o(mY)`$. By (3), (4) and (8) this proves (7).

## Testing only the field of the marked unit

First suppose the gcd of the positive exponents in the minimal polynomial of $\alpha$ is one. Pass to a subsequence with

~~~math
  D\ell/Y\longrightarrow\lambda>0,\qquad
  \ln(h/H_{\parallel}(\alpha))/\ell^2\longrightarrow\tau .
~~~

The first ratio is bounded by (3). We may take $\tau$ finite. We show $\lambda\ll\tau$.

Use a dyadic half of $[t^{-1/4},4t^{-1/4})$ containing $\asymp t^{-1/4}/\ell$ primes, as in the [prime selection for dense fibers](../2026-12-21/iterating-dense-fiber-removal.md#counting-the-remaining-nontorsion-labels). No selected prime divides another selected prime minus one. Discard the primes $r$ for which $\alpha$ is an $`r`$th power in its own field. There are $O(\ell)$ such primes for bounded $\tau$. Indeed by Bézout $\alpha$ is a power in that field with exponent the product $a$ of all of them. Its root $\beta$ generates the same field, giving $`aH_{\parallel}(\alpha)\le aH(\beta)=H(\alpha)\le h`$.

Write $f(z)$ for multiplicity in $G$. At each remaining prime $q$ count labels $(z,i)$ with $1\le i\le f(z)$ for which

~~~math
          \#\{z':(z')^q=z^q,\ f(z')\ge i\}\ge q^{1/12}.
~~~

Call this count $`U_q`$. If $\tau$ is smaller than a sufficiently small absolute multiple of $\lambda$, then

~~~math
            U_q\le D/4\quad\text{except at }O(\ell)\text{ primes}.      \tag{11}
~~~

Here are the details adapting the [dense descent (2)–(6)](../2026-12-21/iterating-dense-fiber-removal.md#a-bound-on-a-list-of-dense-fibers). For $b$ distinct exceptions start with $`F_0=G`$. At step $i$ use the next prime $q$ and the layer cut of $`F_{i-1}`$ with rank $q^{1/36}\le j'\le q^{1/18}$. This cut takes the gcd with the $`j'`$th powered layer evaluated at $T^q$ as $`F_i`$, and writes $`C_i=F_{i-1}/F_i`$. The [two estimates (4)](../2026-12-21/iterating-dense-fiber-removal.md#the-cost-of-a-cut-inside-a-divisor) still hold. The only rank requirements there are $j'\le q$ and $j'$ times the layer cost at most $O(Y/\ell)$, available because the new harmonic sum is still $\gg\ell$. Thus while $i\le c\ell$ for sufficiently small absolute $c$,

~~~math
  E_{F_i}+\tfrac12\sum_{r\le i}E_{C_r}
       \le (1+o(1)+O(i/\ell))Y,\qquad
  E_{F_i}+E_{C_i}\le E_{F_{i-1}}+O(Y/\sqrt\ell).
~~~

The first bound keeps $`E_{F_i}\le2Y`$ as required. As long as $`F_{i-1}`$ contains $\alpha$, (3) gives $`\sum_{r<i}d_{C_r}\ll(o(1)+i/\ell)Y/\ell`$. At each multiplicity level an original fiber counted in $`U_q`$ falling below $j'$ has lost at least half its members. Consequently

~~~math
                      d_{F_i}\ge U_q-2\sum_{r\lt i}d_{C_r}.
~~~

Choose $`b=\lfloor c_1\lambda\ell\rfloor`$ for sufficiently small absolute $`c_1>0`$. Then $`d_{F_i}\ge D/8`$ throughout by induction. Indeed if $`C_i`$ contains $\alpha$, (3) and the second cut bound give $`E_{F_i}\ll(o(1)+i/\ell+1/\sqrt\ell)Y`$, contradicting $`E_{F_i}\gg D\ell`$. Thus $`F_i`$ retains $\alpha$.

For $a$ the product of the $b$ primes, follow the preimages of $\alpha$ back through the cuts. Coprimality gives at least $a^{1/36}$ distinct roots $z$ of $G$ with $z^a=\alpha^a$. The [relative norm argument](../2026-12-21/iterating-dense-fiber-removal.md#paying-for-all-the-ancestors) gives a unit $\gamma\in\mathbb Q(\alpha^a)$ with $\gamma^a=\alpha^a$ and charges each such root $H(\gamma)$ out of $h$. More explicitly $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^a)]$ divides $2\varphi(a)$, hence is coprime to $a$. Combine the relative norm of $\alpha$ with $\alpha^a$ by Bézout to obtain $\gamma$. Each conjugacy class above $\alpha^a$ pays its relative degree times $H(\gamma)$ and has exactly that many representatives above $\alpha^a$. Thus

~~~math
                  h\ge H_{\parallel}(\alpha)a^{1/36}.
~~~

This forces $\tau\gg\lambda$, proving (11) under the stated smallness assumption.

## Why the selected polynomial misses the marked powers

Keep the primes satisfying (11). Cut $G$ separately for each such $q$, now at a rank in $[q^{1/12},q^{1/8}]$ chosen by the same harmonic averaging. Let $`B_q`$ be the quotient by the gcd in that cut. The gcd has degree at most $`U_q\le D/4`$. The [one-prime comparison](../2026-12-21/removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#using-the-first-slope) and (3) show that the divisor complementary to the one retaining $\alpha$ has excess $o(Y)$ and degree $o(Y/\ell)$. Since $`d_{B_q}\ge3D/4`$, $`B_q`$ must retain $\alpha$ and satisfy (4). At every $y$, fewer than $q^{1/8}$ distinct roots of $`B_q`$ have $`q`$th power $y$.

If $r\ne q$ is retained, no root $z$ of $`B_r`$ can have $z^r=\alpha^q$. Otherwise $`[\mathbb Q(z):\mathbb Q(\alpha^q)]<r`$ by counting conjugates in this fiber. Taking the relative norm and using Bézout with $r$ shows that $\alpha^q$ is an $`r`$th power in $\mathbb Q(\alpha^q)$. A second Bézout identity with $q,r$ makes $\alpha$ an $`r`$th power in its own field, excluded by construction.

Thus at $y=\alpha^q$ the list in (5) for $B$ has fewer than $`q^{1/8}<m^{1/5}`$ positive entries. Every $A$ in (6) misses all these marked powers. By (7) this contradicts $\lambda>0$, proving (1) for exponent gcd one.

Finally remove a maximal pure substitution $`P(T)=P_0(T^s)`$ from the minimal polynomial. The [first slope splitting](../2026-12-21/iterating-dense-fiber-removal.md#removing-the-exponent-gcd-assumption) passes to $\alpha^s$ at width $\lceil n/s\rceil$, preserves $t,h$, divides $D$ by $s$ and divides $Y$ by $s$ up to relative $o(1)$. The field shrinks and every admissible unit for $\alpha^s$ is admissible for $\alpha$. Thus the reduced bound implies (1) in general.

This result controls the degree cost relative to the collision count. It allows $t\to0$ and leaves a uniform exponential lower bound open.
