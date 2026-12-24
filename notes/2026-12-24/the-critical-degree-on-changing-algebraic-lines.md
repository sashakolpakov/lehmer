# The critical degree on changing algebraic lines

## A threshold at entries alone

For a nontorsion algebraic unit $\beta$ write $`h_j(\beta)`$ for the Shannon entropy in nats of the sum of a fair random subset of $1,\beta,\ldots,\beta^{j-1}$. Put $`H_\beta=\ln M(\beta)`$ and $d=\deg\beta$. Use the [convex entropy rank](the-convex-entropy-rank-of-connected-lists.md#changing-the-individual-test), with inverse parametrized by $\theta=e^{-t}$,

~~~math
 m=\lfloor1/\theta\rfloor,\qquad
 s(t)=\min_\beta\big(((m+1)\theta-1)h_m(\beta)
                        +(1-m\theta)h_{m+1}(\beta)\big).
~~~

As $t$ increases choose a minimizing unit as in the [line entry test](the-convex-entropy-rank-of-connected-lists.md#the-degree-on-entering-a-different-line), following successive affine pieces in $\theta$ and refining as needed with only finitely many pieces on compact intervals. A line identifies units with equal nonzero integer powers after aligning conjugates. Write $`d_0`$ for the degree of the product of all conjugates of $\beta$ differing from it by roots of unity, including $\beta$ itself. This reduced degree is constant on the line.

Assume uniform exponential growth of ordinary binary subset sums fails, so $s(t)\to0$. There are infinitely many line changes. At a change record the reduced degree of the **incoming** line. Put

~~~math
       W(t)=\left(\frac{\ln t}{t}\right)^3,\qquad
       A(t)=\frac{e^t W(t)}{t^2},\qquad
       C=\limsup_{t\to\infty\ \mathrm{at\ line\ entries}}
                                   \frac{d_0(t)}{A(t)} .
~~~

**Theorem.** For every choice of minimizers as above,

~~~math
                       \boxed{C\ge 27/2 .}                           \tag{1}
~~~

The same lower bound holds for the full degree at entries into different lines, and hence also over changes of unit. More precisely, if $`C<\infty`$ then

~~~math
        \left(\tfrac94-o(1)\right) W(t)\le s(t)
                  \le\left(\tfrac C6+o(1)\right) W(t).              \tag{2}
~~~

In this case at least $`c_C T`$ changes of line occur in $`[T,M_C T]`$ for some constants $`c_C>0`$ and $`M_C>1`$. If $C=27/2$, eventually every active unit has $`d=d_0`$, and for every $\epsilon>0$

~~~math
    \left|\left\{t\in[T,2T]:
        \left|d_0(t)/A(t)-27/2\right|>\epsilon
             \right\}\right|=o(T).                                  \tag{3}
~~~

Here $`d_0(t)`$ at an interior point is the degree of the current line. In this equality case the number of changes in $[T,2T]$ divided by $T$ tends to infinity. Thus an upper bound on the limsup strictly below $27/2$ at entries would suffice for uniform growth. An upper bound of $27/2$ would also suffice if the number of line changes were $O(T)$ along any unbounded sequence of dyadic intervals $[T,2T]$. Neither upper bound is established here.

## A half coefficient for the entropy carried across a cut

For every nontorsion unit let $`h_j=h_j(\beta)`$, $`I_j=h_j-h_{j-1}`$ with $`h_0=0`$, and $`\tau_\beta=\lim_j h_j/j`$. The increments decrease to $`\tau_\beta`$ by the [first-bit argument](the-convex-entropy-rank-of-connected-lists.md#concavity-and-the-exact-derivative). We claim uniformly in the unit and $m\ge1$ that

~~~math
      K_m:=h_m-mI_{m+1}\le h_m-m\tau_\beta
                          \le\tfrac d2\ln m+O(d).                    \tag{4}
~~~

Use two independent length-$`m`$ readings $U,V$ and their total $Y=U+\beta^m V$. Then $`2h_m-h_{2m}=\mathsf H(V\mid Y)`$. At each conjugate $z$ use the centered variable

~~~math
    Z_z=\begin{cases}
         V(z)-\mathbb E V(z),& |z|\le1,
         \\ z^{-m}(U(z)-\mathbb E U(z)),& |z|>1 .
         \end{cases}
~~~

Both have mean square at most $m/4$. For the least integer $`j_z\ge0`$ such that $`|Z_z|\le2^{j_z}\sqrt m`$, we have $`\Pr(j_z>l)\le4^{-l-1}`$ for $l\ge0$. Thus $`\mathbb E j_z\le1/3`$, and comparison to the probabilities $2^{-l-1}$ gives entropy at most $(4/3)\ln2$. The vector of indices costs $O(d)$ nats.

At fixed total and indices the diameter of the possible values of $V$ at each conjugate is at most $`D_z=2^{j_z+1}\sqrt m`$. At expanding conjugates use the equality of totals to take differences of $z^{-m}U(z)$. Divide each coordinate by $`D_z`$. By the nonzero integral norm of any difference, the scaled points have separation at least $`(\prod_z D_z)^{-1/d}`$ in the maximum of the real absolute values and complex moduli. Pack balls of half this radius in real dimension $d$, using equal scales on conjugate pairs. The number of points is at most $`3^d\prod_z D_z`$. This is the [shell argument for carries](../2026-12-17/the-neutral-dimension-in-the-fair-entropy-cost-of-a-carry.md#peeling-the-last-block) applied at both ends of a cut of two equal blocks. Averaging gives

~~~math
                      2h_m-h_{2m}\le\tfrac d2\ln m+O(d).
~~~

Sum at $2^k m$ with weights $2^{-k-1}$ for $k\ge0$ to obtain (4).

On each open piece at time $t$ the exact derivative is $`-s'(t)=e^{-t}K_m`$. In particular the entropy rank slopes also satisfy $`\lambda_{\rm ent}'(s)\ge 2/(d(t+O(1)))`$ with the degree on the corresponding side.

## Reducing the degree multiplier on one line

For every active unit at large $t$, $`d<m`$, $`H_\beta=O(s(t))`$ and $d\to\infty$ by the entropy rank bounds and bounded-degree finiteness. Use the [entropy rate comparison (3)](../2026-12-23/a-change-of-minimizer-for-the-shannon-entropy-of-one-binary-word.md#entropy-and-the-height-at-the-initial-minimum) and the [degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) to obtain

~~~math
  s(t)\ge\tau_\beta\ge H_\beta(1-O(e^{-c/H_\beta}))
                  \ge(9/4-o(1))W(t).                                \tag{5}
~~~

The opposite bound $`\tau_\beta\le H_\beta`$ follows by the embedding box estimate for support as the width tends to infinity at the fixed unit.

Suppose $`C<\infty`$. The bound $`d_0(t)\le(C+o(1))A(t)`$ holds at **every** time for the selected line because $A$ is eventually increasing. We first prove the following for any active $\beta$ satisfying $`d_0\le C_1 A(t)`$ with fixed $`C_1`$.

Write $b$ for its reduced product, $K=\mathbb Q(b)$, $L=\mathbb Q(\beta)$ and $`r=d/d_0`$. The [line construction (6)–(7)](the-buchstab-factor-in-counting-slow-multipliers.md#the-integers-attached-to-the-list) gives $K\subseteq L$, $`H_b=H_\beta`$, and $\beta^r/b$ a root of unity in $L$. The class of $b$ in the unit group of $K$ modulo torsion is primitive. Otherwise a unit $\gamma$ of $K$ with a power of exponent at least two equal to $b$ up to torsion would satisfy $`H_\gamma\le H_\beta/2`$ by the absolute height formula. Testing it with (4) gives

~~~math
      s(t)\le H_\beta/2+\tfrac12 d_0 e^{-t}(t+O(1))
                  \le (1/2+o(1))s(t),
~~~

a contradiction by (5) and $`d_0 e^{-t}t\ll W(t)/t`$.

Put $\mathcal A=\mathbb Q^{\rm ab}$. By [exclusion of full substitutions](the-convex-entropy-rank-of-connected-lists.md#the-degree-on-entering-a-different-line), $L\subseteq\mathcal A K$ and $\mathcal A L=\mathcal A K$. Thus $L/K$ is abelian. Writing $`k_E=[E\cap\mathcal A:\mathbb Q]`$ for a number field $E$, the compositum formula gives $`k_L=r k_K`$.

In fact $K$ contains all $r$-th roots of unity. Let $\eta$ generate the roots of unity of $L$, of order $N$. For each $\sigma\in\mathrm{Gal}(L/K)$ write $`\sigma\beta=\beta\eta^{c_\sigma}`$ and $`\sigma\eta=\eta^{v_\sigma}`$. The first equality follows because $\beta^r/b$ is torsion. By commutation

~~~math
       (v_\sigma-1)c_\rho=(v_\rho-1)c_\sigma\pmod N .
~~~

Let $`g=\gcd(N,(v_\sigma-1)_\sigma)`$, the number of roots of unity in $K$. Bézout gives an integer $a$ with $`gc_\rho=(v_\rho-1)a\bmod N`$ for every $\rho$. Then $\gamma=\beta^g\eta^{-a}$ belongs to $K$. Modulo torsion there, $\gamma^r=b^g$. Primitivity of $b$ implies $r\mid g$.

Consequently $`k_L\ge r\varphi(r)\ge r^{3/2}/\sqrt2`$. The [relative height estimate (1)](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate), with $d\le e^t$, gives

~~~math
                   r\ll (s(t)/W(t))^{2/3}.                           \tag{6}
~~~

## Integrating the derivative twice

At all regular times use (4) and (6) on the selected line. With constants depending on the finite bound for $C$,

~~~math
       -s'(t)\ll d_0 r t e^{-t}
                \ll \frac{W(t)}t\left(\frac{s(t)}{W(t)}\right)^{2/3}
                =s(t)^{2/3}\frac{\ln t}{t^2}.
~~~

Integrating the derivative of $s^{1/3}$ to infinity proves $s(t)\ll W(t)$. All integrations use local piecewise smoothness and continuity. In particular the entropy error $`H_\beta e^{-c/H_\beta}`$ is now $o(W(t)/t)$.

For the second integration test the reduced product $b$ itself. By (4) its interpolated entropy is at most $`H_\beta+\tfrac12 d_0 e^{-t}(t+O(1))`$. On the active piece $`s(t)=I_{m+1}+e^{-t}K_m`$ and $`I_{m+1}\ge\tau_\beta`$. Therefore

~~~math
    -s'(t)\le s(t)-\tau_\beta
          \le \tfrac12 d_0(t)e^{-t}(t+O(1))+o(W(t)/t)
          \le (C/2+o(1))\,W(t)/t .                                \tag{7}
~~~

Since $`\int_T^\infty W(t)\,dt/t\sim W(T)/3`$, this proves (2) and hence (1).

Choose fixed $`M_C>1`$ so large that $`s(T)-s(M_C T)\gg W(T)`$ by (2). During any one visit to a line in $`[T,M_C T]`$, its first time $u$ in that interval gives $`d_0\ll A(u)`$. The integral of the degree term of (7) on that visit is $`O(d_0 u e^{-u})=O(W(T)/T)`$. The remaining error over the whole interval is $o(W(T))$. This proves the asserted lower bound on the number of changes.

## Rigidity at equality

Suppose $C=27/2$, so $s(t)\sim (9/4)W(t)$. The [relative height estimate](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) gives $`k_L=O(1)`$ for every active unit, and thus $`d/d_0=O(1)`$ even at ties. Also $\ln d\sim t$ and $`H_\beta\sim(9/4)W(t)`$ by (5), since $\ln d\le t$.

First use the chosen minimizer. We have $d=O(A(t))$. At widths $m,m+1,\lfloor m/2\rfloor$ the [full leading entropy excess (1)](the-full-leading-excess-at-the-cubic-threshold.md#binary-readings-at-bounded-powers) gives

~~~math
           h_j(\beta)=jH_\beta+(1+o(1))dt/2 .                       \tag{8}
~~~

Indeed the length divided by $dt$ is $\gg t^4/(\ln t)^3$, more than the required factor $(\ln t/\ln\ln t)^3$. For any other active unit the first-bit lower bound in [the derivative calculation](the-convex-entropy-rank-of-connected-lists.md#concavity-and-the-exact-derivative) gives $d\ll e^t s(t)^{4/3}/\ln(1/s(t))\ll e^t(\ln t)^3/t^4$. This also suffices for (8). Thus all the estimates are uniform at ties.

Interpolation in (8) and the test at $b$ used for (7) give $`d\le(1+o(1))d_0`$, forcing $`d=d_0`$. Concavity of the entropy at $\beta$ gives

~~~math
     I_{m+1}\le\frac{h_m-h_{\lfloor m/2\rfloor}}{m-\lfloor m/2\rfloor}
                    =H_\beta+o(dt/m).
~~~

It follows from (4) and (8) that $`K_m\sim dt/2`$. In (7) the last upper bound must be attained in the integrated leading term on $[T,2T]$, since its integral is asymptotic to $s(T)-s(2T)$ by (2) at equality. The weight $W(t)/t$ is comparable to $W(T)/T$ there. Together with $`d_0(t)/A(t)\le27/2+o(1)`$, this proves (3).

Finally, on any visit to a line the numerator $`d_0(t)`$ stays fixed and $(\ln A)'\ge1/2$ eventually. The portion satisfying $`|d_0(t)/A(t)-27/2|\le\epsilon`$ therefore has length $O(\epsilon)$ for $`0<\epsilon<1`$. By (3) these portions cover all but $o(T)$ of $[T,2T]$. Sending $\epsilon$ to zero proves the last assertion.
