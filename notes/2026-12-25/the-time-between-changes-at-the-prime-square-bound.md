# The time between changes at the prime square bound

## A count and an averaged degree bound

Consider the assertion that some absolute $c>0$ gives

~~~math
     \left|\sum_{j=0}^{n-1}\{0,x^j\}\right|\ge e^{cn},
       \qquad n=\lceil\log_2 p\rceil,\quad \mathop{\mathrm{ord}}_p(x)\ge n
~~~

for every odd prime $p$ and eligible $x$ in its multiplicative group. We derive a necessary condition for failure using the degrees and the lengths of time for which individual algebraic units minimize the entropy of the **whole** binary word.

For a nontorsion algebraic unit $\alpha$ let $h_m(\alpha)$ denote the Shannon entropy in nats of a fair binary sum on $1,\alpha,\ldots,\alpha^{m-1}$. For $n=e^t$ and $m=\lfloor n\rfloor$ put

~~~math
   s(t)=\min_\alpha
          \frac{(m+1-n)h_m(\alpha)+(n-m)h_{m+1}(\alpha)}{n}.
~~~

Follow any [locally finite choice of minimizing units](../2026-12-24/the-critical-degree-on-changing-algebraic-lines.md#a-threshold-at-entries-alone). Two units belong to the same line if some nonzero integer powers agree after choosing conjugates. Count an entry when the chosen line changes. At time $v$ write $d_0(v)$ for the degree of the product of all conjugates of the chosen unit differing from it by a root of unity, including the unit itself. This degree stays fixed during a visit to one line.

Take $Z=t/\ln t$, $W=Z^{-3}$, $`\rho_*(t)=4t/(27W)`$, and $F_0$ from the [finite prime maxima](the-prime-square-term-in-the-ordinary-binary-count.md#a-bound-for-the-whole-word). Write $\rho_0(t)$ for $\rho$ at its maximizer, unique for all large $t$. For each fixed $a\ge0$ set

~~~math
     D_0(t)=\frac{2e^t}{t\rho_0(t)},\qquad
     D_a^+(t)=D_0(t)\left(1+\frac{20\ln t+a\sqrt{\ln t}}{t}\right).
~~~

The [previous entry bound (9)](../2026-12-24/the-degree-correction-in-the-finite-prime-bound.md#a-sharper-necessary-degree-at-a-change-of-line) gives the coefficient $20$ in a limsup. Here we allow the degree to exceed the displayed comparison function and charge the excess according to its duration. Let $N(T)$ count the **distinct reduced degrees** of the selected units during $[T,2T]$. Count each value once even if the selection returns to it. Use $[u]_+=\max(u,0)$ and define

~~~math
 \begin{aligned}
 A(a)&=\limsup_{T\to\infty}\frac{\rho_*(T)}{2\sqrt{\ln T}}
      \int_T^\infty v e^{-v}
              [d_0(v)-D_a^+(v)]_+\,dv,
 \\ B&=\liminf_{T\to\infty}\frac{\sqrt{\ln T}}{T^2}N(T),
 \\ C&=\limsup_{t\to\infty\ \text{at entries}}
       \frac{t}{\sqrt{\ln t}}
       \left(\frac{d_0(t)}{D_0(t)}-1-\frac{20\ln t}{t}\right).
 \end{aligned}
~~~

At entries use the incoming degree.

**Theorem.** If uniform exponential growth fails then for every fixed $a\ge0$, writing $A=A(a)$,

~~~math
       \boxed{\displaystyle
         M=A+\frac a4-\frac8{135}\ \ge\ 0,\qquad
         B\ \ge\ \frac{19}{128(\sqrt A+\sqrt M)^2}.}                  \tag{1}
~~~

Moreover

~~~math
             \boxed{\displaystyle
               C\ge\frac{32}{135}+\frac{19}{32B}.}                  \tag{2}
~~~

Use $1/0=\infty$ and $1/\infty=0$. In particular $A(0)<8/135$ would suffice for uniform exponential growth, even allowing arbitrarily large isolated degrees. If $A(0)$ is finite, failure requires at least order $T^2/\sqrt{\ln T}$ distinct reduced degrees on every sufficiently late interval $[T,2T]$. If $C=32/135$, then $N(T)\sqrt{\ln T}/T^2\to\infty$. We still lack an upper bound that would rule out (1) or (2).

## Integrating with no pointwise degree cap

Assume failure. By the [entropy minimum criterion](../2026-12-24/the-convex-entropy-rank-of-connected-lists.md#the-degree-on-entering-a-different-line) we have $s(t)\to0$ and there are infinitely many entries. From the [prime weight derivative](../2026-12-24/the-degree-correction-in-the-finite-prime-bound.md#control-of-the-optimizing-weights) and [moment estimate (3)](the-prime-square-term-in-the-ordinary-binary-count.md#precision-of-the-maximizing-weights),

~~~math
 \begin{gathered}
   -F_0'(t)=1/\rho_0(t),\qquad
   \rho_0(t)/\rho_*(t)=1+O(\ln\ln t/\ln t),
   \\ |\ln\rho_0(t+h)-\ln\rho_0(t)|\ll h/t\qquad (0\le h\le1).
 \end{gathered}                                                       \tag{3}
~~~

Thus $D_0,D_a^+$ are eventually increasing. Write

~~~math
 U(v)=\frac{[d_0(v)-D_a^+(v)]_+}{D_0(v)},\qquad
 P(v)=\frac{[D_a^+(v)-d_0(v)]_+}{D_0(v)} .
~~~

Before multiplication by $`\rho_*(T)/\sqrt{\ln T}`$, the quantity defining $A$ is $`\int_T^\infty U(v)\,dv/\rho_0(v)`$. First suppose $A<\infty$. By (3) we have $`\int_R^{2R}U(v)\,dv=O(\sqrt{\ln R})`$. Also

~~~math
              d_0(v)/D_0(v)
                = 1+(20\ln v+a\sqrt{\ln v})/v+U(v)-P(v).                         \tag{4}
~~~

We first show $s(t)=O(W(t))$. Let $d$ and $H$ be the degree and log Mahler measure of the active unit at a regular time $t$. The [entropy estimates (4)–(5)](../2026-12-24/the-critical-degree-on-changing-algebraic-lines.md#a-half-coefficient-for-the-entropy-carried-across-a-cut) give

~~~math
 s\gg W,\qquad H\le(1+o(1))s,\qquad
               0\le-s'\le\min\{s,\tfrac12 d e^{-t}(t+O(1))\}.
~~~

If $d_0 t e^{-t}<s/2$, the reduced product is primitive modulo torsion among units of its field. Indeed, a proper root up to torsion in the same field would have degree at most $d_0$ and log measure at most $H/2$. Testing this unit gives $s\le H/2+d_0 e^{-t}(t+O(1))/2\le(3/4+o(1))s$. With primitivity established, the [field argument for (6)](../2026-12-24/the-critical-degree-on-changing-algebraic-lines.md#reducing-the-degree-multiplier-on-one-line) gives $d/d_0\ll(s/W)^{2/3}$. The pointwise degree hypothesis used there served only to prove primitivity. If $d_0 t e^{-t}\ge s/2$, use $-s'\le s$ directly. In both cases

~~~math
         -(s^{1/3})'\ll d_0 t e^{-t} W^{-2/3}
                      \ll (1+U(t))\frac{\ln t}{t^2}.
~~~

Integrating to infinity on successive dyadic intervals gives $s(t)^{1/3}\ll\ln t/t$ as required. All integrations use continuity and local piecewise smoothness.

Now the [sharper slope estimate in the entry argument](../2026-12-24/the-degree-correction-in-the-finite-prime-bound.md#propagation-between-entries) gives $-s'\le d_0 e^{-t}(t+O(1))/2+O(H e^{-c/H})$ for some $c>0$. Indeed one tests the reduced product for the upper bound on $s$ and bounds the current entropy increment from below by the entropy rate. Since $H=O(W)$, the last error is $`o(1/(t\rho_*(t)))`$. Integrating (4) with (3) yields

~~~math
 s(T)-F_0(T)
 \le \int_T^\infty\frac{U(v)-P(v)}{\rho_0(v)}\,dv
            +\frac{5\ln T+(a/4)\sqrt{\ln T}+O(\ln\ln T)}{\rho_*(T)} .                   \tag{5}
~~~

Here $`\int_T^\infty (20\ln v+a\sqrt{\ln v})\,dv/(v\rho_0(v))`$ gives the displayed main term by (3) and one integration by parts. The integrated error from $O((1+U)/(v\rho_0))$ is $`O(1/\rho_*(T))`$ by finiteness of $A$.

For the reverse bound use the [prime square estimate (1)](the-prime-square-term-in-the-ordinary-binary-count.md#a-bound-for-the-whole-word) at both integer lengths bracketing $e^T$. At either length, test its maximum $F$ with the $F_0(T)$ optimizer. This is allowed since [the optimizing support](../2026-12-24/the-degree-correction-in-the-finite-prime-bound.md#control-of-the-optimizing-weights) ends below $5Y(T)/4$, strictly inside both cutoffs $2Y(\ln m)$ and $2Y(\ln(m+1))$ for large $T$, where $m=\lfloor e^T\rfloor$ and $Y(t)=4Z^2\ln Z/3$. With fixed weights the change in the objective from rounding is $O(e^{-T}/\rho_0(T))$. Interpolating and then minimizing yields

~~~math
 \begin{aligned}
 s(T)-F_0(T)
 &\ge \frac{\ln(\rho_0(T)T/2)+1}{\rho_0(T)}
           +\left(\frac8{135}+o(1)\right)\frac{\sqrt{\ln T}}{\rho_*(T)}
 \\ &=\frac{5\ln T+(8/135+o(1))\sqrt{\ln T}}{\rho_*(T)} .
 \end{aligned}
~~~

Here (3) costs only $O(\ln\ln T)$ inside the last numerator. Subtracting from (5) gives

~~~math
       \int_T^\infty \frac{P(v)}{\rho_0(v)}\,dv
          \le\left(A+\frac a4-\frac8{135}+o(1)\right)
                               \frac{\sqrt{\ln T}}{\rho_*(T)}.         \tag{6}
~~~

This proves $M\ge0$. If $A$ is infinite, (1) is automatic.

## Using every starting time

Assume $A$ finite. For either $(f,J)=(P,M)$ or $(U,A)$ we have, uniformly for $1\le y\le2$,

~~~math
   \frac1{\sqrt{\ln T}}\int_{yT}^{2T} (v/T)^{-4}f(v)\,dv
                           \le J y^{-4}+o(1).
~~~

Indeed use (6) or the definition of $A$ starting at $yT$, truncate at $2T$ and use (3). Add the estimate at one to the estimates integrated against $`6y^5\,dy`$ from $1$ to $3/2$. Changing the order of integration gives, for $w(x)=x^{-4}\min(x,3/2)^6$,

~~~math
      \int_T^{2T} w(v/T)f(v)\,dv
                 \le \left(\frac{19}4 J+o(1)\right)\sqrt{\ln T},
                    \qquad 1+\int_1^{3/2}6y\,dy=\frac{19}4 .          \tag{7}
~~~

## Time spent at one degree

For every degree $d'$ used in $[T,2T]$, mark the time $b$ when $D_a^+(b)=d'$. If the degree is below the entire range mark $T$, and if above mark $2T$. This is well defined by (3) and continuity. At times with $d_0(v)=d'$,

~~~math
 \begin{aligned}
   U(v)&\ge 1-\exp(-(1-O_a(1/T))(b-v)) &&(v\le b),
   \\ P(v)&\ge 1-\exp(-(1-O_a(1/T))(v-b)) &&(v\ge b).
 \end{aligned}
~~~

Indeed the log increase of $D_a^+$ on any subinterval of $[T,2T]$ of length $h$ is $h+O_a(h/T)$ by summing (3) over steps of length at most one. Use $D_a^+\ge D_0$ and $e^x-1\ge1-e^{-x}$ for $x\ge0$. Clipping a mark to an endpoint can only weaken the corresponding bound.

Omit times farther than $T^{-1/3}$ from their mark. Their total length is $O(T^{1/3}\sqrt{\ln T})=o(T)$ by (7) for both functions and positivity of the minimum of $w$. For each degree let $l_-,l_+$ be its remaining lengths on the left and right of its mark. A set of length $l$ on one side has integral of distance from the mark at least $l^2/2$, by filling the closest interval first. Thus the contribution of this degree to the left side of (7) is at least

~~~math
       (1-o(1)) w(b/T)l_-^2/2\quad\text{for }U,\qquad
       (1-o(1)) w(b/T)l_+^2/2\quad\text{for }P .
~~~

The errors are uniform by continuity of $w$. Summing once per distinct degree gives

~~~math
          \sum_{d'} (l_-+l_+)\sqrt{w(b/T)}
                =T\left(\int_1^2\sqrt{w(x)}\,dx+o(1)\right)
                =T(19/16+o(1)).
~~~

The integral splits into $`\int_1^{3/2}x\,dx`$ and $(3/2)^3\int_{3/2}^2 x^{-2}dx$. Cauchy–Schwarz applied separately to the two sides of the marks, followed by (7), gives

~~~math
   T(19/16+o(1))\le
       \sqrt{(19/2)N(T)\sqrt{\ln T}}\,
                       (\sqrt A+\sqrt M+o(1)).
~~~

This proves (1), including the case where both square roots vanish.

Finally if $C<\infty$, take any $a>\max(C,0)$. The incoming degree at every sufficiently late entry is at most $D_a^+$ at that time. The same holds throughout the visit by monotonicity, so $A(a)=0$. Now (1) forces $a\ge32/135+19/(32B)$. Taking $a$ down to $\max(C,0)$ proves (2).
