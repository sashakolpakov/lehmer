# The second term of minimum doubling at most scales

Use the [almost invariant set problem](additive-doubling-and-one-almost-invariant-set.md#the-finite-question). At each fixed integer $m\ge2$, let $`k_m`$ be the lower limit, as the prime $p$ tends to infinity, of the minimum of

~~~math
      \ln\frac{|W+W|}{|W|},\qquad
      W\subset\mathbb F_p,\quad |W|=\lfloor\sqrt p\rfloor,\quad
      \mathop{\mathrm{ord}}_p(x)>\sqrt p,\quad
      |W\cap xW|\ge (1-1/m)|W|.
~~~

For a nontorsion algebraic unit $\alpha$ write $`u_i=\ln|\alpha_i|`$ at its $d$ conjugates, counting a complex pair twice. Put

~~~math
 \begin{aligned}
 H&=\sum_i(u_i)_+,\qquad E(v)=\sum_i\ln(1+e^{-v|u_i|}),
 \\ f(v)&=vH+E(v)=d\ln2+\sum_i\ln\cosh(vu_i/2),
 \\ b_m&=\min_\alpha f(m),\qquad a_m=b_m/m,\qquad h=\inf_\alpha H.
 \end{aligned}
~~~

The minimum exists since $f(m)\ge\max(d\ln2,mH)$ bounds both the degree and the measure on every sublevel set. The sequence $`a_m`$ decreases weakly to $h$, by taking the infimum of $H+E(m)/m$ and comparing to each fixed unit.

## The correction from an integer lag

Define

~~~math
       \psi(v)=\max_{s=1,2,\ldots}sv e^{-sv}\quad(v>0),
                  \qquad \psi(0)=e^{-1}.
~~~

**Theorem.** Outside a set of logarithmic density zero,

~~~math
        \boxed{\displaystyle
         k_m=b_m-\ln b_m+\ln\psi(h)+o(1).}                            \tag{1}
~~~

The same holds at $m=2^j$ outside a set of exponents $j$ of natural density zero. If $h>0$ it holds at **all** sufficiently large scales in the sense that the error tends to zero without any deletions. In particular the constant term in (1) is $-1$ under failure of uniform growth.

There is a quantitative statement with a finite-scale correction. For

~~~math
        R_m=k_m-b_m+\ln b_m-\ln\psi(a_m)
~~~

we have, as $X\to\infty$,

~~~math
       \boxed{\displaystyle
         \sum_{m_0\le m\le X}\frac{|R_m|}{m}
             +\sum_{m_0\le 2^j\le X}|R_{2^j}|
                    \ll (\ln\ln X)^2 .}                             \tag{2}
~~~

Here $`m_0`$ is a sufficiently large absolute constant. These estimates also hold with the smaller order interval $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$ and after discarding a vanishing proportion of primes in each dyadic interval at each fixed $m$.

The proof uses the lower bound from one lag, and a construction in which a chosen fraction of the shorter runs is kept. This fraction matters even for a fixed field. It matches the best **integer** lag, including a tie between successive lags.

## The uniform lower estimate

Set $`\lambda_m=(\ln\ln m/\ln m)^3`$. We use the [comparison (9) and its proof](additive-doubling-and-one-almost-invariant-set.md#comparing-the-two-finite-costs), giving

~~~math
       b_m\gg m\lambda_m,\qquad
       k_m\le b_m-\ln m+O(\ln\ln m),\qquad a_m<1/2                  \tag{3}
~~~

for all sufficiently large $m$. The last bound follows with room to spare from the cubic $T^3-T-1$. For a minimizing unit of $`b_m`$, $`d\le b_m/\ln2<m`$ and $`H\gg\lambda_m`$ by the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md).

For $v>0$ one maximizing index in $\psi(v)$ is

~~~math
        s(v)=\left\lceil\frac1{1-e^{-v}}\right\rceil-1 .
~~~

Indeed the ratio of two successive values is $(1+1/s)e^{-v}$. This choice gives $`s(v)<1/(1-e^{-v})`$ even at ties and $s(v)=1/v+O(1)$ for $v\le1/2$. In particular $\psi$ is continuous also at zero.

The [lag estimate (5)](additive-doubling-and-one-almost-invariant-set.md#the-lower-bound-from-successive-overlaps) supplies one lift $\gamma$ for $`k_m`$ with

~~~math
       k_m\ge f_\gamma(m-s)+\ln(s/m)
                         \qquad(1\le s\le m).
~~~

The case $s=m$ uses the degree bound there. At $s=1$, (3) gives $`H_\gamma\le(k_m+\ln m)/(m-1)\le a_m+O(\ln m/m)<1/2`$. Thus $\gamma$ is a unit. Since $`f_\gamma'\le H_\gamma\le f_\gamma(m)/m`$, we have $`f_\gamma(m-s)\ge (1-s/m)f_\gamma(m)\ge(1-s/m)b_m`$. Using $`s=s(a_m)=O(1/\lambda_m)`$ gives

~~~math
       \boxed{\displaystyle
       k_m\ge b_m-sa_m+\ln(s/m)
            = b_m-\ln b_m+\ln\psi(a_m).}                             \tag{4}
~~~

In particular $`R_m\ge0`$ at every sufficiently large $m$.

## Filling a fraction of the shorter runs

Take a unit minimizing $`b_m`$, write $\delta=1-e^{-H}$, $s=s(H)$ and $M=m-s$. We have

~~~math
        \delta<1/s\le e^H-1=\delta+\delta^2 e^H,\qquad
        s=O(1/H),\qquad M\ge2
~~~

for large $m$. Work in real embedding space with one real coordinate for each real embedding and one plane for each complex pair. Let $B$ be a product of intervals $[-1,1]$ and closed unit discs. Use volume for $`|\cdot|`$ until returning to prime fields. Put $T^rB$ for the box with radii $`e^{ru_i}`$, and $`C_r`$ for that with radii $`e^{r(u_i)_+}`$. Write $T^r$ for the corresponding positive diagonal map, which preserves volume. Multiplication by $\alpha$ acts on these boxes as $T$, since rotations and signs preserve the centered factors. The two diagonal families commute.

In $`C_M`$, consider consecutive visits under multiplication by $\alpha$. The set of initial points for at least $\ell$ specified visits, without prescribing the preceding visit, has volume

~~~math
    \left|\bigcap_{i=0}^{\ell-1}\alpha^{-i} C_M\right|
                        =e^{(M-\ell+1)H}|B| .
~~~

Only the expanding coordinates are restricted by the forward visits. Excluding also a visit immediately before and a visit immediately after these $\ell$ positions, by inclusion-exclusion the points starting a run of length exactly $\ell$ have volume

~~~math
                       \delta^2 e^{(M-\ell+1)H}|B|.                  \tag{5}
~~~

Let $`W_0=\bigcup_{i=0}^M T^i B`$. This is the set of points belonging to runs of length at least $M+1$, since the box for $M+1$ specified visits is $B$. It has volume $`(1+M\delta)|B|`$ and $`|W_0\setminus\alpha W_0|=\delta|B|`$. Indeed membership in the successive boxes is an interval of indices and adjacent boxes overlap in fraction $1-\delta$.

For any $`\delta\le c<1/s`$, choose a subset $D$ of the initial points of runs of length exactly $M$ with volume $`(c-\delta)|B|`$. This is possible by (5), and we can cut with a coordinate half-space so the boundary has measure zero. Put

~~~math
        W_c=W_0\cup\bigcup_{i=0}^{M-1}\alpha^i D .
~~~

The added levels are disjoint from one another and from $`W_0`$. Only their initial points have no predecessor in $`W_c`$, since the preceding visit is outside $`C_M`$. Thus

~~~math
      |W_c|=(1+Mc)|B|,\qquad
      \frac{|W_c\setminus\alpha W_c|}{|W_c|}
                      =\frac{c}{1+Mc}<\frac1m .                     \tag{6}
~~~

This is a strict inequality for every $c$ used. All points of $`W_c`$ belong to runs of length at least $M$, so

~~~math
                    W_c\subseteq\bigcup_{i=0}^{M-1}T^i C_1 .
~~~

## Summing the two endpoint families

Write $J=M-1$ and $`U=\bigcup_{i=0}^J T^iB`$. The last containment gives $`|W_c+W_c|\le e^H|U+U|`$ since the diagonal map taking $B$ to $`C_1`$ has determinant $e^H$. We claim

~~~math
 \begin{aligned}
       |U+U|/|B|
          &\le e^{f(J)}+\int_0^J e^{f(t)}(H-f'(t))\,dt
          \\ &=e^{f(0)}+H\int_0^J e^{f(t)}\,dt .
 \end{aligned} \tag{7}
~~~

At fixed $i+l$, the product $T^iB+T^lB$ has radii $`2e^{(i+l)u_a/2}\cosh((i-l)u_a/2)`$ at coordinate $a$. It is therefore contained in the product for the largest separation. The two families that remain are

~~~math
       Z_r=B+T^rB,\qquad Z'_r=T^{J-r}B+T^JB,\qquad 0\le r\le J .
~~~

Both products have volume $`e^{f(r)}|B|`$ and $`Z_J=Z'_J`$. Traverse both lists in decreasing order of $r$. In $`Z_r`$ the factors larger than their predecessors in $`Z_{r+1}`$ are those with $`u_i<0`$. Therefore

~~~math
 \frac{|Z_r\setminus Z_{r+1}|}{|B|}
    =e^{f(r)}
       \left(1-\prod_{u_i<0}
                  \frac{1+e^{(r+1)u_i}}{1+e^{ru_i}}\right)
    \le e^{f(r)}\int_r^{r+1}\sum_{u_i<0}
                        \frac{|u_i|}{1+e^{t|u_i|}}\,dt .
~~~

The inequality uses $1-e^{-v}\le v$. In $`Z'_r`$ the radii are $`e^{Ju_i}(1+e^{-ru_i})`$, so the same bound uses $`u_i>0`$. The two integrands sum to $H-f'(t)$. Replacing $e^{f(r)}$ by $e^{f(t)}$ only increases the bound, by monotonicity. Summing gives the first line of (7), and integrating the derivative of $e^{f(t)}$ gives the second.

For fixed $m,\alpha,c$ use the [large-order reductions and scaling of the boxes](additive-doubling-and-one-almost-invariant-set.md#matching-the-cost-up-to-an-absolute-constant). In detail, let $n=\lfloor\sqrt p\rfloor$ and choose $R$ so that the volume of $`R W_c`$ divided by the covolume of $\mathbb Z[\alpha]$ equals $n(1+n^{-1/(2d)})$. For these finite unions of products, differences and half-space cuts, the error of the lattice count is $`O_{\alpha,m,c}(1+R^{d-1})`$ by covering the boundary with cells. The estimate applies to $`W_c`$, its intersection with $`\alpha W_c`$, and the containing sumset given by the dilation of $U+U$. The lattice is preserved by $\alpha$ and reduction is injective on the points of $`R W_c`$ because differences have absolute norm $`O_{\alpha,m,c}(R^d)<p`$. Keep exactly $n$ points. The excess is $o(n)$ and (6) absorbs the loss of at most twice the excess in the overlap. The sumset can only shrink. The reductions exist at a positive fraction of primes at each sufficiently large bit length with $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$ because $`H<1/2`$.

Let $c$ increase to $1/s$ **after** passing to the lower limit in the primes. The denominator $1+Mc$ tends to $m/s$. We obtain

~~~math
       e^{k_m}\le\frac{s e^H}{m}
          \left(e^{f(J)}+\int_0^J e^{f(t)}(H-f'(t))\,dt\right).       \tag{8}
~~~

## Controlling the error by a single change of scale

Put

~~~math
       \eta_m=2-\frac{b_{2m}}{b_m},\qquad x=\frac{E(m)}{b_m}.
~~~

Here $x$ is a real fraction at the minimizing unit of $`b_m`$. Testing this same unit at $2m$ gives

~~~math
       0\le x\le\eta_m\le1,\qquad mH=(1-x)b_m,                       \tag{9}
~~~

since $E(2m)\le E(m)$ and $`b_m`$ is nondecreasing. We show that whenever $`\eta_m\le1/2`$,

~~~math
       0\le R_m\ll \eta_m\ln(2/\eta_m)+1/b_m .                       \tag{10}
~~~

The lower bound on $`R_m`$ is already supplied by (4). We use $y\ln(2/y)=0$ at $y=0$.

In this range $`d\le b_m/\ln2\ll mH`$. Let $`z_i=|u_i|/2`$, so $`\sum z_i=H`$. For $m/2\le t\le m$,

~~~math
        f'(t)=\sum_i z_i\tanh(tz_i)
             \ge \frac{tH^2}{d+tH}\gg H,\qquad
        0\le f''(t)\ll d/m^2 .
~~~

Use $\tanh y\ge y/(1+y)$ for $y\ge0$, Cauchy–Schwarz and boundedness of $y^2/\cosh^2 y$. At the endpoint put $`p_i=e^{-m|u_i|}`$ and $`P_0=\sum_i p_i`$. We have $`E(m)\le P_0\le2E(m)`$. Concavity of $-p\ln p$ gives

~~~math
       m(H-f'(m))\le\sum_i p_i\ln(1/p_i)
              \le P_0\ln(d/P_0)\ll b_m x\ln(2/x).
~~~

Consequently for $m/2\le t\le m$,

~~~math
       0\le H-f'(t)\ll Hx\ln(2/x)+d(m-t)/m^2.                        \tag{11}
~~~

Here $J=m-s-1$ and $s+1\ll1/H$, so $J\ge3m/4$ eventually. Integrating (11) from $J$ to $m$ gives

~~~math
        H+f(J)=b_m-sH+O\left(x\ln(2/x)+1/b_m\right).
~~~

To estimate the integral in (8), divide by $e^{f(J)}$. The portion before $m/2$ is at most $`mH e^{-c_0 mH}`$ for an absolute $`c_0>0`$ by the slope bound on $[m/2,J]$. On that latter interval use (11) and $`e^{f(t)-f(J)}\le e^{-c_0 H(J-t)}`$. The resulting bound is

~~~math
  \ll x\ln(2/x)+
      \frac{d}{m^2}\left(\frac{m-J}{H}+\frac1{H^2}\right)
  \ll x\ln(2/x)+1/b_m.
~~~

Taking logs in (8) now gives $`k_m\le b_m-sH+\ln(s/m)+O(x\ln(2/x)+1/b_m)`$. Since $`s(a_m-H)=O(x)`$ and $`s a_m e^{-s a_m}\le\psi(a_m)`$, this proves (10) by (9).

## Summation over the scales

For any $m$, $`\eta_m=2(1-a_{2m}/a_m)\le 2\ln(a_m/a_{2m})`$. On dyadic indices this telescopes. On a block $`2^j\le m<2^{j+1}`$, bound the log ratio by $`\ln(a_{2^j}/a_{2^{j+2}})`$ and use $\sum 1/m=O(1)$ on the block. The bound $`a_m\gg\lambda_m`$ in (3) therefore shows that the two sums in (2), with $`\eta_m`$ replacing $`|R_m|`$, are $O(\ln\ln X)$.

The term $`1/b_m`$ is summable with both weights. For $`\eta_m\le1/2`$, the contribution of $`\eta_m\ln(2/\eta_m)`$ is $O((\ln\ln X)^2)$ by concavity, since the total weight is $O(\ln X)$. For $`\eta_m>1/2`$ the total weight is $O(\ln\ln X)$ and $`|R_m|\ll\ln\ln m`$ by (3)–(4). This proves (2).

In each weighting one may discard those indices with $`|R_m|>(\ln\ln m)^3/\ln m`$. By eventual monotonicity of this threshold and (2), the discarded weight is $o(\ln X)$. Now $`a_m\to h`$ and $\psi$ is continuous, giving (1). When $h>0$ the ratio $`a_{2m}/a_m`$ tends to one, so (4) and (10) apply with a vanishing error at all scales.

## A consequence for the sets approaching the minimum

At any sequence of scales with $`\eta_m\to0`$, each lift $\gamma$ from the lower estimate satisfies

~~~math
    f_\gamma(m)=b_m+o(1),\qquad E_\gamma(m)=o(b_m),\qquad
                       \deg\gamma=o(b_m).
~~~

Indeed, keeping the slack in (4) at $`s=s(a_m)`$ gives

~~~math
   R_m\ge(1-s/m)(f_\gamma(m)-b_m)
             +(s/m)E_\gamma(m)+E_\gamma(m-s)-E_\gamma(m).
~~~

All terms on the right are nonnegative. Since $`s\ll1/a_m`$ and $`sa_m`$ is bounded away from zero, (10) gives the first two assertions. For $d'=\deg\gamma$, Jensen's inequality yields $`E_\gamma(m)\ge d'\ln(1+\exp(-2mH_\gamma/d'))`$. As $`mH_\gamma\le f_\gamma(m)`$, this rules out $`d'\gg b_m`$ on any subsequence.

Suppose $h=0$. Work through indices where $`\eta_m\to0`$, which include a set of logarithmic density one by the same weighted estimate. At each such $m$ take any sequence in the finite problem with log doubling tending to $`k_m`$. All limiting assertions below use the primes first, then $m$. Set $`s=s(a_m)`$, $r=m-s$ and

~~~math
            V=\bigcap_{i=0}^r x^{-i} W .
~~~

Here $x$ again denotes the multiplier in the prime field. Then $`s\sim m/b_m\to\infty`$, and

~~~math
       \boxed{\displaystyle
          \frac{|V|}{|W|}\sim\frac1{b_m},\qquad
          \frac{|V+x^r V|}{|W+W|}\longrightarrow1 .}                \tag{12}
~~~

Thus the starts of long runs, a vanishing fraction of the points, account for almost the entire sumset using just two positions of the run.

Indeed successive intersections remove at most $`|W|/m`$ at each step, so $`|V|\ge s|W|/m`$. Pass to the same lift as in (4). The [cyclic carry bound (5)](cyclic-carry-for-a-dilate-in-a-proper-subfield.md#powers-and-sharpness) applies to the lifted $V$, since $`|W+xW|=O_m(|W|)`$ and the inner limit keeps $m$ fixed. Hence

~~~math
        \liminf_{p\to\infty}\frac{|V+x^r V|}{|V|}
                        \ge e^{f_\gamma(r)}
                        \ge \exp(b_m-sa_m).
~~~

Since $V+x^rV\subseteq W+W$ and $`k_m=b_m-sa_m+\ln(s/m)+o(1)`$ by (4) and (10), both bounds in (12) follow. Subsequences can be taken at each fixed $m$ to realize either extreme limit, so the conclusion holds for every such sequence. The proof also works for any integer $s'$ with $`s'a_m\to1`$ in place of $s$, since $`\ln(s'a_m)-s'a_m\to-1=\ln\psi(0)`$.

These estimates determine the correction at most scales. They still allow the leading term $`b_m`$ to be sublinear, which is the open case in the exponential lower bound.
