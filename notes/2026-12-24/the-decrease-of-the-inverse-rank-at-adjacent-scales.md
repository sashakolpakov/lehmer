# The decrease of the inverse rank at adjacent scales

## A bound for two consecutive decreases

Use the [exact rank formula (2)–(3)](the-exact-rank-at-a-common-base-for-slow-binary-generators.md#an-experiment-at-the-original-bit-length). For a nontorsion algebraic unit $\alpha$ let $`H_\alpha=\ln M(\alpha)`$ and let $`S_j`$ be the log number of ordinary binary sums at its first $j$ powers starting at one. For $`0<\theta\le1`$ put $m=\lfloor1/\theta\rfloor$ and

~~~math
 D_\alpha(\theta)=((m+1)\theta-1)S_m+(1-m\theta)S_{m+1},
 \qquad
 \kappa(s)=\max_\alpha |\{\theta:D_\alpha(\theta)\le s\}|.
~~~

The bars denote length. Call every maximizing unit active at $s$. For small $s$ with $\kappa(s)>0$ define $s(t)$ by $\kappa(s(t))=e^{-t}$. This inverse exists by [continuity and strict increase on the positive part](the-exact-rank-at-a-common-base-for-slow-binary-generators.md#regularity-of-the-limiting-count).

**Theorem.** Uniformly as $s$ tends to zero through levels of positive rank, the largest admissible row parameter satisfies

~~~math
           \sup_{\alpha,\theta:D_\alpha(\theta)\le s}\theta
                        =(1+o(1))\kappa(s).                          \tag{1}
~~~

For every fixed $a>0$, writing $s=s(t)$, one has

~~~math
      0\lt s(t-a)-s(t)\ll_a s(t)-s(t+a).                               \tag{2}
~~~

The second decrease is therefore at least a fixed fraction of the first. More precisely, outside a set of $t$ of finite logarithmic measure, the upper factor in (2) can be taken to be $e^a+o(1)$.

**Necessary concentration.** Suppose uniform exponential growth fails. For every $C>3$ there is a set of $t$ of lower logarithmic density at least $1-3/C$ on which **every** active unit satisfies

~~~math
         \boxed{\displaystyle
             0<1-\frac{H_\alpha}{s(t)}\le\frac C t .}                \tag{3}
~~~

Here lower logarithmic density means the lower limit of the integral of $dt/t$ on the set in $[1,T]$, divided by $\ln T$. In particular there are arbitrarily large $t$ with the upper bound $(3+o(1))/t$ simultaneously for all active units. The proof uses only finite differences of the inverse, so corners need no exception.

## Moving a single admissible row

Fix $`D_\alpha(\theta)\le s`$. We have $`S_m/m\le 2s`$ by monotonicity of $`S_j`$. Use the primitive gcd $F$ of the minimizing lattice at width $m$ and threshold $\ln\sqrt2$ from the [two-block estimates (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). Write

~~~math
       f=\deg F,\qquad H=\ln M(F),\qquad X=S_m-mH,\qquad \delta=s-H .
~~~

Here $F$ is monic with unit constant term and $F(\alpha)=0$. The estimates give $X\gg f\ln(1/s)$ and $`E_F(m)\ll X`$, where $`E_F(m)`$ is the log volume of the first $m$ coefficient shifts minus $mH$. Since $`\theta S_m\le s`$, we have $X\le m\delta+s$. In particular $\delta>0$ and $\theta X\le(1+o(1))\delta$.

At all later widths the [uniform estimate (24)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) gives

~~~math
           S_j\le jH+X+o(X)(1+\ln(j/m)),\qquad j\ge m .
~~~

For $`0<u\le1`$ both row lengths at $u\theta$ are at least $m$ and at most $3m/u$. The coefficients in the row formula sum to $u\theta$, and their length-weighted sum is one. Since $u\ln(3/u)$ is bounded,

~~~math
              D_\alpha(u\theta)\le H+(u+o(1))\delta                 \tag{4}
~~~

uniformly. Taking all $u\le1-o(1)$, with the loss large enough to cover the error, proves $\kappa(s)\ge(1-o(1))\theta$. Conversely the length of any sublevel set is at most its supremum. This proves (1).

Now take any active $\alpha$ and its largest admissible $\theta$, which exists by continuity away from zero. Then $\theta\ge\kappa(s)$. Applying (4) to the entire range $`0<u\le e^{-a}`$ gives

~~~math
             s(t)-s(t+a)\ge (1-e^{-a}-o(1))\delta .                  \tag{5}
~~~

In the other direction, for $j\le m$ the [recurrence volume bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) gives $`S_j\le jH+O(E_F(m)+f)\le jH+O(X)`$ by monotonicity of the shift excess. For $`j<f`$ use $`S_j\le f\ln2`$. Together with the later-width bound at $m+1$ this proves $`D_\alpha(u\theta)\le H+O_a(\delta)`$ for $1\le u\le e^a$. The argument $e^a\theta$ is below one eventually by (1). Using (4) as well gives $`s(t-a)\le s(t)+O_a(\delta)`$, proving (2).

If $`H=H_\alpha`$, then for $j\le m$ the [earlier support inequality (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) gives

~~~math
       S_j\le jH+X+(\deg\alpha)\ln64=jH+X+o(X).
~~~

In this case (4) extends to $u\le e^a$ with $a$ fixed. It gives $s(t-a)-s(t)\le(e^a-1+o(1))\delta$, which together with (5) gives the sharper factor.

## Excluding additional factors at most levels

For the rest suppose the ranks stay positive down to zero, as is equivalent to failure by the exact rank formula. Otherwise all the preceding statements for sufficiently small positive-rank levels are vacuous. Let $A(t)=\ln(1/s(t))$. The [upper bound (4) for the rank](the-exact-rank-at-a-common-base-for-slow-binary-generators.md#an-experiment-at-the-original-bit-length) gives $t\gg A(t)e^{A(t)/3}$, hence

~~~math
                     A(t)\le3\ln t+O(1).                             \tag{6}
~~~

Except on a set of finite logarithmic measure we have

~~~math
                       s(t+8\ln t)>0.8s(t).                         \tag{7}
~~~

Indeed on $[R,2R]$ the integral in $dt$ of $A(t+8\ln t)-A(t)$ is $O((\ln R)^2)$, by monotonicity, replacing the shift by $8\ln(2R)$ and cancelling the common interval. On the exceptional set the integrand is at least $\ln(5/4)$. Divide by $R$ and sum over dyadic $R$.

At every large $t$ satisfying (7), each active $\alpha$ and its largest admissible $\theta$ give $`H=H_\alpha`$. Indeed $f\le m\le e^t$. If $F$ contained two nontorsion factors counted with multiplicity, one would have a root $\beta$ with $`H_\beta\le H/2<s(t)/2`$ and degree at most $e^t$. The [lower estimate (6) for rank](the-exact-rank-at-a-common-base-for-slow-binary-generators.md#comparison-with-the-degree-and-measure) would give

~~~math
              \kappa(0.8s(t))\gg \frac{s(t)e^{-t}}{t}
                       \gg e^{-t}t^{-4},
~~~

using (6). Yet (7) gives $\kappa(0.8s(t))\le e^{-t}t^{-8}$. This proves the claim and the sharper form of (2).

## Integrating the forward decrease

At every level satisfying (7), inequality (5) now gives simultaneously for all active units

~~~math
          A(t+a)-A(t)
            \ge(1-e^{-a}-o(1))\left(1-\frac{H_\alpha}{s(t)}\right).
~~~

The integral of the left side in $dt$ from a fixed sufficiently large point through $T$ is at most $`aA(T+a)\le3a\ln T+O_a(1)`$. For fixed $`0<\epsilon<1-e^{-a}`$, failure of (3) at large $t$ requires either failure of (7) or a left side exceeding $(1-e^{-a}-\epsilon)C/t$. Integrating gives upper logarithmic density at most $3a/(C(1-e^{-a}-\epsilon))$ for those failures. Let $\epsilon$ decrease to zero. The bad set for (3) itself is measurable since each unit's sublevel length is continuous and the list of units is countable. Letting $a$ decrease to zero proves (3). This bounds the gap for the active units relative to their own levels. It leaves open whether arbitrarily small positive levels exist.
