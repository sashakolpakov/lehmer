# The Abel average of the multiplicative moments at full width

## When a polynomial upper bound must break

For every $n$-bit prime $p$ and $x$ of order at least $n$, take

```math
      Y=\sum_{j=0}^{n-1}\{0,x^j\},\qquad
                 A=Y\setminus\{0\},\qquad N=|A|.
```

For integers $k\ge1$ form the multiplicative character moments

```math
 \begin{aligned}
   F_k&=\frac1{p-1}\sum_{\chi}
          \left|\frac1{\sqrt{N}}\sum_{a\in A}\chi(a)\right|^{2k}
      \\ &=\frac{\#\{(a,b)\in A^k\times A^k:
                      a_1\cdots a_k=b_1\cdots b_k\}}{N^k}.
 \end{aligned}                                                        \tag{1}
```

Use every multiplicative character, including the trivial one. The second identity follows from orthogonality. Each distinct nonzero reading is counted once in the character sum.

**Dichotomy.** Exactly one of the following holds.

* For some fixed $k\ge2$, $`F_k\ge e^{cn}`$ at all sufficiently large bit lengths and all eligible inputs, with $c>0$ fixed.
* For each fixed $K\ge2$, at every sufficiently large bit length there is a single eligible pair satisfying
```math
        F_k\le C_K n^{(k-1)^2}
                              \qquad (2\le k\le K).                    \tag{2}
```
  In fact such pairs occur at a positive fraction of the primes, depending on $K$.

The first alternative is equivalent to uniform exponential growth of $`|Y|`$. So it suffices to prove, for **one** fixed $k$,

```math
             \boxed{\displaystyle
             \limsup_{n\to\infty}\min_{p,x}
                      \frac{F_k}{n^{(k-1)^2}}=+\infty .}             \tag{3}
```

No rate of divergence is needed. For instance, when $k=2$ the denominator is just $n$. A version using only $k=2$ and allowing a fixed multiple of the width is given at the end. The divergent lower bound in (3) remains open.

## The whole sequence of moments

Write $H(\alpha)=\ln M(\alpha)$ for a nontorsion algebraic unit, $h$ for the infimum of these positive numbers and $`H_D`$ for the minimum with degree at most $D$. Use $`t_+=\max(0,t)`$ and set

```math
       g=\min(h,1/100),\qquad
       f_r(t)=(1-r)\sum_{k=1}^\infty r^{k-1}(kt-\ln2)_+
                             \qquad(0\lt r<1).
```

This is a known function of one real variable. For $t>0$, with $j=\lfloor(\ln2)/t\rfloor$, summation gives

```math
          f_r(t)=r^j\left((j+1)t-\ln2+\frac{rt}{1-r}\right),
                        \qquad f_r(0)=0.
```

There is an exact limit for every fixed $r$. Minimize the whole series at one pair, defining

```math
 \begin{gathered}
       B_n(r)=\min_{p,x}\frac{1-r}{n}\sum_{k=1}^\infty
                                  r^{k-1}\ln F_k,
       \\ \boxed{\displaystyle
          \lim_{n\to\infty}\min\{B_n(r),f_r(1/100)\}= f_r(g).}
 \end{gathered}                                                       \tag{4}
```

In (4) truncating after $K$ changes the value by at most $(\ln2)r^K(K+1/(1-r))$, since $`1\le F_k\le N^k`$. The inversion from a positive lower bound to a finite moment uses this tail estimate. The reverse estimate uses a simultaneous upper bound on **all** moment orders, including orders beyond the first large moment.

## An estimate at every reduction

Take a unit $\alpha$ of degree $d$, $H=H(\alpha)\le1/100$, and write $`D_0=d\ln(2d)`$. Suppose $d\ln(2n)=o(n)$ and let $x$ be any reduction of $\alpha$ in the prime field. Uniformly for $k\ge1$ we have

```math
 \boxed{\begin{aligned}
       0\ &\le\ \ln F_k-(k\ln N-\ln(p-1))_+
          \\ &\le (k-1)^2\ln(2+n/k)+O(k^2 D_0).
 \end{aligned}}                                                       \tag{5}
```

The lower bound uses the diagonal solutions and Cauchy–Schwarz over $p-1$ possible products. The upper bound extends the [fixed Salem moment calculation](../2026-12-12/fixed-moments-of-the-number-of-ordinary-salem-factorizations.md) to varying fields in every signature in this range. It also handles different native products meeting in a single residue. The constant is absolute.

Use all embeddings, pairing complex conjugates. Write $\nu$ for the number of conjugates of modulus one. The [ordinary count with neutral conjugates (1) and (4)](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums) gives bounds $`|\sigma y|\le R_\sigma`$ for every native reading $y$, with

```math
    T=\sum_\sigma\ln R_\sigma=nH+\nu\ln n+O(D_0),\qquad
           \ln N=T+O(D_0),\qquad T\ll n.                             \tag{6}
```

Indeed take $`R_\sigma=n`$ on the unit circle and $`\max(1,|\sigma\alpha|)^n/(1-e^{-|\ln|\sigma\alpha||})`$ elsewhere. All readings transfer injectively, since a nonzero difference has absolute norm at most $`2^d e^T<p`$. Removing zero costs at most $\ln2$ in the logarithm. The order condition holds by the same norm argument for $\alpha^i-1$ through $n$.

### Counting ideals and generators with uniform constants

Let $L=\mathbb Q(\alpha)$ and work in its maximal order. For $Z\ge1$ the number of integral ideals of norm at most $Z$ is

```math
                             \le Z\exp(O(D_0)).                       \tag{7}
```

Here and below ideals are nonzero. To see (7), the field discriminant satisfies $`\ln|\Delta|\ll D_0`$ by the conjugate Vandermonde bound $`|\Delta|\le d^d e^{2(d-1)H}`$. In an ideal $I$ choose a nonzero element $a$ with every modulus at most $`C(|\Delta|^{1/2}{\rm N}I)^{1/d}`$ by the convex body theorem on its archimedean lattice, of covolume $`2^{-r_2}|\Delta|^{1/2}{\rm N}I`$ for $`r_2`$ complex places. Packing using the nonzero integral difference norm gives at most $`Z\exp(O(D_0))`$ possible $a$. The residual ideal $(a)/I$ has norm at most $`C^d|\Delta|^{1/2}`$. There are at most $`C^{2d}|\Delta|\zeta_L(2)\le C^{2d}|\Delta|\zeta(2)^d`$ such ideals by the Euler product. Together these data determine $I$.

For a fixed principal ideal $I$ of log norm $T-b$, its generators in the reading box number at most

```math
                       \exp(O(d))(1+b/d)^d \quad (b\ge0).            \tag{8}
```

The nonnegative deficits $`\ln R_\sigma-\ln|\sigma a|`$ sum to $b$. Their floors have at most $\binom{\lfloor b\rfloor+d}{d}$ possibilities. Within one box divide by a fixed generator there. The resulting units have every modulus at most $e$, so integral difference packing bounds their number by $(1+2e)^d$.

### Native moment bound

For each equality of two native products, allocate the prime ideal factors in a $k$ by $k$ matrix of integral ideals $`I_{ij}`$ with row products $`(a_i)`$ and column products $`(b_j)`$. This can always be done by pairing the copies of each prime ideal on the two sides. Counting all such allocations gives an upper bound.

Let $`m_{ij}=\lfloor\ln {\rm N} I_{ij}\rfloor`$, and put $t=\lfloor T\rfloor$. Let $`u_i=t-\sum_j m_{ij}`$ and $`v_j=t-\sum_i m_{ij}`$, nonnegative integers with the same total $w$. For fixed entries $`m_{ij}`$ the number of matrices of ideals is at most

```math
                      \exp(kt-w+O(k^2 D_0))
```

by (7). The generator deficits in (8) are at most $`u_i+1`$ and $`v_j+1`$. Dropping the equality of actual products after enforcing the ideal equality, the generator cost is at most $\exp(O(kd)+w/2)$, by $\ln(1+y)\le y/4+O(1)$.

For fixed deficits the upper left $(k-1)$ by $(k-1)$ entries determine all the others. They are nonnegative with sum at most $kt$, so for $k\ge2$ the number of choices is at most

```math
            \binom{kt+(k-1)^2}{(k-1)^2}
                \le \exp(O(k^2))(2+n/k)^{(k-1)^2}.
```

Summing the remaining weight $e^{-w/2}$ over the two deficit lists costs at most $(1-e^{-1/4})^{-2k}$ by splitting it equally. For $k=1$ the moment is trivial. Thus if $`r_k(z)`$ counts ordered factorizations into $k$ nonzero native readings, allowing repetitions and counting each reading once regardless of word multiplicity,

```math
     \sum_z r_k(z)^2\le N^k (2+n/k)^{(k-1)^2}\exp(O(k^2D_0)).          \tag{9}
```

### When different products meet after reduction

Inside one residue, any two distinct native products have difference of absolute norm at least $p$. Divide the coordinates by $`R_\sigma^k`$. The points are in the unit ball for the maximum norm with mutual separation at least $(p e^{-kT})^{1/d}$. Packing disjoint balls bounds their number by

```math
              (1+2(e^{kT}/p)^{1/d})^d
                   \le 3^d\max(1,e^{kT}/p).
```

Apply Cauchy–Schwarz inside each residue and then (9). By (6) the final extra factor is at most $`\exp(O(kD_0))\max(1,N^k/(p-1))`$. This proves (5).

## Taking the minimum and reversing the Abel estimate

For all eligible $p,x$ the [one-in-sixty-eight estimate (2)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives
```math
        \ln N\ge n\min\{1/100,H_{\lfloor n/40\rfloor}\}-\ln2 .
```
Use the lower bound of (5), which holds for every set. This yields
```math
        B_n(r)\ge f_r(\min\{1/100,H_{\lfloor n/40\rfloor}\})
                           -\frac{\ln2}{n(1-r)}.                      \tag{10}
```

For the upper bound let $2\le D\le n/\ln^2 n$ with $`H_D\le1/100`$. Use a minimizing unit of degree $d\le D$. There are degree-one reductions at $n$-bit primes for all sufficiently large $n$, uniformly here. Indeed the [prime ideal estimate (1)](../2026-12-20/prime-ideal-counts-at-exponential-degrees.md) applies since $d\le n$ and $`\ln|\Delta|\ll d\ln(2d)`$. For a fixed unit the ordinary fixed-field prime ideal theorem alone suffices. At these reductions the upper bound in (5) and the count (6) give
```math
       \ln F_k\le n(kH_D-\ln2)_+
             +O\left(kD\ln(2n)+k^2 D\ln(2D)+k^2\ln(2n)\right).
```
Here $\ln(p-1)=n\ln2+O(1)$. Summation gives
```math
               B_n(r)\le f_r(H_D)+
                    O\left(\frac{D\ln(2n)}{n(1-r)^3}\right).          \tag{11}
```
In particular for $`h<1/100`$ use any fixed sufficiently large $D$, take the upper limit in $n$, then let $D$ tend to infinity. For $h\ge1/100$ the lower bound alone settles the capped expression in (4). This proves (4) since $`f_r`$ is continuous and increasing.

For the Tauberian direction suppose $`B_n(r)\ge a>0`$ along a subsequence for one fixed $r$. Choose $K$ so the tail is less than $a/2$. At every eligible input on this subsequence some $k\le K$ has $`\ln F_k\ge an/2`$. In fact the same bound holds at $K$ itself by monotonicity of the moments. Indeed the nonnegative random variable $`|\sum_{b\in A}\chi(b)|^2/N`$ for a uniform character has mean one. Monotonicity of its $L^k$ norms gives $`F_K\ge F_k^{K/k}\ge F_k`$. Conversely a positive lower bound on $`\ln F_K/n`$ yields a positive lower bound on the average from the weight $(1-r)r^{K-1}$ alone.

Now $h>0$ gives the first alternative by choosing $k$ with $kg>\ln2$ and using the same inputs as in (10). Also $`F_k\le N^k`$, so this alternative implies uniform exponential growth. If $h=0$, choose one fixed unit with $`0<H<\min(1/100,(\ln2)/K)`$. Its reductions at every large bit length satisfy $`K\ln N<\ln(p-1)`$ by (6). Thus (5) gives (2) simultaneously, including the power of $n$ stated there. At least a positive fraction of the primes work, since each prime underlies at most $d$ degree-one places. These same reductions, taking $H$ arbitrarily small, rule out uniform exponential growth. This proves the dichotomy and (3).

## A fourth moment with no choice of moment order

For a positive integer $C$ use $`Y_{Cn}(x)=\sum_{j=0}^{Cn-1}\{0,x^j\}`$ in place of $Y$ in (1). Write $`F_2(C)`$ for the resulting fourth moment, keeping the original $n$-bit primes. Then uniform exponential growth is equivalent to
```math
             \boxed{\displaystyle
     \text{for some fixed }C,\qquad
       \limsup_{n\to\infty}\ \min_{p,\ \mathop{\mathrm{ord}}_p(x)\ge6n}
                         \frac{F_2(C)}{n}=+\infty .}                 \tag{12}
```
In fact if growth holds, the [plane coverage argument](../2026-12-21/palindromic-sums-and-nonzero-shifts-in-a-prime-cycle.md#full-palindromic-coverage-at-larger-orders) gives $`Y_{Cn}=\mathbb F_p`$ at all these inputs for a fixed $C$, by projecting onto the first coordinate and rescaling. Then $`F_2(C)=p-1`$. Conversely for any proposed $C$ under failure choose a fixed unit with $`0<H<\min(1/100,(\ln2)/(2C+6))`$. Its reductions have order exceeding $6n$ by the norm of $\alpha^i-1$, and the norm bound on differences transfers the whole binary set through $Cn$. The argument of (6)–(9) at this width gives $`F_2(C)\ll_{\alpha,C} n`$, since $`2CnH+O_\alpha(\ln n)<\ln p`$. This proves (12).

Thus it suffices to force an unbounded factor over $n$ in the normalized fourth moment of the **full set** at some fixed multiple of the bit length. Allowing arbitrary subsets changes the question. The [sharp translated-subset calculation](the-sharp-scale-for-products-in-a-fixed-number-field.md) shows how much larger the normalized moment can be on those subsets.

## One band of ratios removes the factor of n

There is a stronger sufficient test that asks only for an unbounded quantity. At the width $Cn$ in (12) let $`B=Y_{Cn}(x)`$, $`M=|B|`$ and define
```math
 \begin{aligned}
      U(a)&=\max_{b\in\mathbb F_p}|B\cap(aB+b)|,
      \\ W_C(p,x)&=\max_{2\le t\le M}
          \frac{t^2}{M^2}\#\{a\in\mathbb F_p^\times:U(a)\ge t\}.
 \end{aligned}
```
Use integer thresholds. Then uniform exponential growth is equivalent to
```math
         \boxed{\displaystyle
      \text{for some fixed } C,\qquad
        \limsup_{n\to\infty}\min_{p,\ \mathop{\mathrm{ord}}_p(x)\ge6n}
                                      W_C(p,x)=+\infty.}             \tag{13}
```
This remains true if the count is restricted to $`t\le U(a)<2t`$. It is also true for either count with the intercept fixed to zero for all slopes. Thus one can allow an independent intercept for every slope when trying to prove a lower bound. The exclusion of $t=1$ matters for this freedom.

Under uniform growth take the same $C$ as for (12). Then $M=p$ and $t=p$ works for every slope in every version. Conversely take the same fixed unit as in the proof of failure of (12), with $B$ identified with its native readings. Let $`R_\sigma`$ and $T$ be as in (6) at width $Cn$, so $`e^T\ll_{\alpha,C} M`$.

Suppose an affine map of slope $a$ has $l=U(a)\ge2$ matches, written $`y_i=ax_i+b`$ with $`x_i,y_i\in B`$. All $`x_i`$ are distinct, and so are the $`y_i`$. Denote the lifted entries by the same letters. The quotient $`z=(y_2-y_1)/(x_2-x_1)`$ reduces to $a$, and
```math
             y_i-y_1=z(x_i-x_1)
```
in the number field for every $i$. Indeed clear the denominator. Each resulting difference reduces to zero and has absolute norm at most $`8^d e^{2T}<p`$ if nonzero.

Write $(z)=I/J$ with coprime integral ideals. Differences $`x_i-x_j`$ lie in $J$ and have modulus at most $`2R_\sigma/\max(1,|\sigma z|)`$ at each embedding. Write
```math
                 H_L(z)=\ln{\rm N}J+
                              \sum_\sigma\ln\max(1,|\sigma z|).
```
Scale the coordinates by dividing by $`R_\sigma/\max(1,|\sigma z|)`$. The points have diameter at most two and are separated by at least $`\exp((H_L(z)-T)/d)`$ since every nonzero difference has norm at least $\mathrm N J$. The presence of two points makes this separation bound at most two. Packing gives $`l\le 6^d\exp(T-H_L(z))`$.

Distinct slopes give distinct lifts. By the [height packing bound (3)](../2026-12-19/products-of-two-ordinary-binary-sums-at-every-prime.md#how-many-slopes-have-a-given-height) at most $\exp(2h+O(d))$ field elements have $`H_L(z)\le h`$. Consequently
```math
              \#\{a: U(a)\ge t\}\ll_{\alpha,C} (M/t)^2
                           \qquad(2\le t\le M).
```
This gives a bounded $`W_C`$ at the same reductions, proving (13). For comparison the [earlier slope estimate (5)](../2026-12-19/products-of-two-ordinary-binary-sums-at-every-prime.md#the-direction-estimate-for-a-square) works without a fixed field and has a growing error factor.

Summing the bound over dyadic bands recovers the linear factor of (12) because there are $`O_C(n)`$ bands. The new test needs a gain in only one band, which may depend on both the prime and the multiplier. Establishing this gain remains open.
