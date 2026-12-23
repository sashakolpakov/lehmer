# Summability over blocks of eligible inputs

We bound the actual loss in the number of representations and the actual doubling at the [prescribed widths](one-prescribed-width-for-the-tauberian-rank-test.md#the-finite-inequality). The bounds hold simultaneously over all eligible inputs. The first estimate uses no hypothesis on the speed of decay of the smallest log measures. When the upper limit in the rank test is finite we also get an asymptotic for the sum over all later indices.

## The block bound

At index $`k`$ use $`b=\lceil\log_2 k\rceil`$, $`n=kb^8`$ and $`q=2^{n-kb^2}`$. For each allowed input in the $`n`$-bit prime window, let $`A`$ be the distinct binary sums of the first $`n`$ powers and $`m`$ the number of ordered representations by two elements of $`A`$ at rank $`|A|`$, in descending order. The score is $`m^n/|A|^{n+k}`$. Retain every input at least as good as the $`q`$-th best prime, scoring each prime by its best input. Use either of the two order conditions in the linked test. Put

~~~math
             V=\ln(|A|/m),\qquad K=\ln(|A+A|/|A|),\qquad S=\ln|A|.
~~~

Let $`I_j`$ consist of integers $`2^j\le k<2^{j+1}`$. For sufficiently large $`j`$ define

~~~math
      B_j=\max_{k\in I_j,\ \mathrm{eligible\ inputs}}
                             \left(\frac Vk+\frac{K}{jk}\right).
~~~

Suppose throughout that uniform exponential growth fails. Write $`H`$ for the log Mahler measure of a nontorsion algebraic unit and $`d`$ for its degree. Set $`\tau=10^{-5}`$ and $`h(x)=\min(\{\tau\}\cup\{H:d\le x\})`$. Then $`h(x)\to0`$ by the [fixed-unit criterion](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit). We have

~~~math
 \boxed{\begin{aligned}
 B_j&\ll h(2^j/j^3)-h(2^{j+1})+j^{-2},
 \\ \sum_{j\ge J}\frac{B_j}{\ln j}
          &\ll h(2^J/J^3)+\frac1{J\ln J}.
 \end{aligned}}                                                        \tag{1}
~~~

In particular, outside a set of block indices $`j`$ with finite sum of $`1/j`$, uniformly over the whole block and all eligible inputs,

~~~math
              V=o\left(\frac{k\ln\ln k}{\ln k}\right),\qquad
                          K=o(k\ln\ln k).                              \tag{2}
~~~

This is a natural density one statement in the block index $`j`$. Outside a possibly larger set with finite sum of $`1/(j\ln j)`$ we have the stronger bounds

~~~math
                          V=o(k/\ln k),\qquad K=o(k).                  \tag{3}
~~~

The latter exceptional set estimate alone need not give natural density zero. For example, the union of the integer intervals $`[2^{2^l},2^{2^l+1}]`$ for positive integers $`l`$ has finite sum of $`1/(j\ln j)`$ and positive upper natural density.

For the proof use the [cost estimates (6)–(9)](one-prescribed-width-for-the-tauberian-rank-test.md#the-costs-at-one-width). Every eligible input lifts for large $`k`$ to a unit of degree $`d_k=o(k)`$ and log measure $`H_k\le S/n`$, with $`d_k\ll1+V`$. These bounds are uniform since any violating sequence could be chosen as the selections in that proof. In particular $`K\ll(1+V)\ln k`$ and $`S/n\ge h(2^{j+1})`$ on $`I_j`$. The unit realizing $`h(2^j/j^3)`$ supplies at least $`q`$ primes at the width for each $`k\in I_j`$. Its loss $`V`$ is $`O((2^j/j^3)\ln n)`$, and its $`S/n`$ differs from its log measure by $`O((2^j/j^3)(\ln n)/n)`$. Thus every selected input satisfies

~~~math
                 \frac Vk+h(2^{j+1})
                      \le\frac Vk+\frac Sn
                      \le h(2^j/j^3)+O(j^{-2}).
~~~

This proves the first bound. The difference of record values charges each decrease of the nonincreasing function $`h`$ at most $`O(\ln i)`$ times if it occurs at degree in $`[2^i,2^{i+1})`$. Indeed the relevant indices satisfy $`i-1\le j\le i+1+3\log_2 j`$. Their weights $`1/\ln j`$ sum to $`O(1)`$. For $`j\ge J`$ all charged decreases are strictly above $`2^J/J^3`$ for large $`J`$, proving the second bound.

The sum of $`1/j`$ over $`jB_j/\ln j>\epsilon`$ is finite for every $`\epsilon>0`$, by (1). For thresholds $`1/l`$ discard exceptional indices only beyond a starting index chosen to make this sum at most $`2^{-l}`$. Outside the union, $`j B_j/\ln j\to0`$. This proves (2), since a set of finite harmonic sum has natural density zero by bounding its count after any fixed cutoff by the end index times the harmonic tail. Using $`1/(j\ln j)`$ and $`jB_j>\epsilon`$ in the same argument proves (3).

## An exact tail when the rate is small

Write

~~~math
 a=\tfrac12\ln(4/3),\qquad c_1=\ln(3\sqrt3/4),\qquad
 L(x)=\left(\frac{\ln\ln x}{\ln x}\right)^3,\qquad
                \lambda(x)=\frac{L(x)}{\ln x},\qquad e_x=x\lambda(x).
~~~

At each large integer $`k`$ choose any eligible input and take $`U_k`$ equal to either $`V`$ or $`aK/\ln2`$. The statistic and the input may vary arbitrarily with $`k`$. For real $`x>0`$ put

~~~math
 G(x)=\min\big(\{\tau x\}\cup\{xH+ad:0\lt H\le\tau\}\big),\qquad
                       g(x)=G(x)/x .
~~~

Assume in this section $`h(x)\ln x\to0`$. Then

~~~math
      \boxed{\displaystyle
            \sum_{k\ge N}\frac{U_k}{k^2}\sim g(N),\qquad
            \sum_{j\ge J}\max_{k\in I_j}\frac{U_k}{k}
                                \ll g(2^J).}                          \tag{4}
~~~

In particular the maxima may include every eligible choice and both statistics at each index. We prove this by comparing a selected input directly with the ideal degree prices just to either side of the index.

Choose a winning degree $`D(x)`$ for $`G(x)`$, taking zero for the clip. The minimization uses finitely many lines on compact intervals by the cost bound on the degree and bounded-degree finiteness. The degrees are nondecreasing by comparing two winners at each other's index. Also $`g(x)\to0`$ by comparison with fixed units, so the clip eventually loses. Integrating the derivative between changes of line gives

~~~math
                g(x)=\int_x^\infty\frac{aD(v)}{v^2}\,dv .             \tag{5}
~~~

As $`D(x)\le\tau x/a<x`$, we have $`g(x)\ge h(x)\ge(9/4-o(1))L(x)`$ by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). For the upper bound, the same competitor as in (1) gives $`g(k)=o(1/\ln k)`$ and $`V/k+S/n=o(1/\ln k)`$. Monotonicity extends the bound on $`g`$ to real indices. Thus both types of units have $`H\ln k\to0`$ at indices comparable to $`k`$.

Fix $`t>1`$. We claim uniformly

~~~math
 \boxed{\displaystyle
     (1-o(1))aD(k/t)-o(e_k)\ \le\ U_k
                              \le\ (1+o(1))aD(tk)+o(e_k).}           \tag{6}
~~~

Let $`x`$ be either $`k/t`$ or $`tk`$, with ideal winner $`D=D(x)`$ of log measure $`H'`$. By [finite cost formula (8) and competition (9)](one-prescribed-width-for-the-tauberian-rank-test.md#the-costs-at-one-width) at the width for $`k`$, the selected lift and this competitor satisfy

~~~math
 \begin{aligned}
  k(H_k-H')+a(d_k-D)&\le o(d_k+D+e_k),
 \\ x(H_k-H')+a(d_k-D)&\ge 0 .
 \end{aligned}
~~~

The second inequality is ideal optimality at $`x`$. Subtraction of $`k/x`$ times the second inequality from the first gives $`(1-k/x)a(d_k-D)\le o(d_k+D+e_k)`$. At $`tk`$ this bounds $`d_k`$ from above and at $`k/t`$ from below, absorbing the small coefficient of $`d_k`$. Since $`U_k=a d_k+o(d_k+e_k)`$, (6) follows.

For the upper sum in (4), monotonicity on $`[k,k+1]`$ gives

~~~math
        \sum_{k\ge N}\frac{aD(tk)}{k^2}
               \le(1+1/N)t g(tN)\le (1+1/N)t g(N).
~~~

Using $`[k-1,k]`$ for $`k>N`$ gives the reverse bound $`(1-1/N)g(N/t)/t\ge(1-1/N)g(N)/t`$ for the sum with $`D(k/t)`$. The total contribution of the $`o(e_k)`$ errors after division by $`k^2`$ is $`o(L(N))`$ by the [tail integral](the-sharp-energy-cost-at-small-logarithmic-rates.md#the-threshold-at-all-indices). Now (6) gives the first part of (4) by taking $`t`$ down to one. For the block estimate take $`t=2`$ and use

~~~math
 \max_{k\in I_j}\frac{U_k}{k}
       \le(1+o(1))\frac{aD(2^{j+2})}{2^j}+o(\lambda(2^j))
       \le(8+o(1))(g(2^{j+2})-g(2^{j+3}))+o(\lambda(2^j))
~~~

by (5). The sum of the errors is $`o(L(2^J))`$, proving (4).

Since $`g(2^J)=o(1/J)`$, (4) in particular gives $`V,K=o(k/(\ln k)^2)`$ uniformly throughout a set of whole blocks of natural density one. Indeed for every $`\epsilon>0`$ the number of blocks in $`J\le j\le2J`$ with maximum above $`\epsilon/j^2`$ is $`o(J)`$ by (4). Summing over dyadic ranges gives natural density zero for each fixed threshold. To take thresholds down to zero, use $`1/l`$ starting at indices so large that the fraction of exceptions through any later index at that threshold is at most $`1/l`$. The previously used thresholds are larger, so their exceptions are already included.

## A finite upper limit and its endpoint

Let $`A_*`$ be the upper limit from the [exposed degree records](exposed-degree-records-and-the-tauberian-threshold.md#degree-records), and suppose it is finite. Write $`M=c_1 A_*\ge27/4`$. The [change of degree price (10)](one-prescribed-width-for-the-tauberian-rank-test.md#comparing-the-selected-costs-with-degree-records) gives

~~~math
                       \limsup_{x\to\infty}\frac{aD(x)}{e_x}=M .
~~~

This applies at real $`x`$ by rounding up to obtain the upper bound and using integer indices for the lower bound. Thus (5) gives $`g(x)\le(M/3+o(1))L(x)`$. In particular $`h(x)\ln x\to0`$ as required in (4). In this case

~~~math
        \boxed{\displaystyle
                \sum_{k\ge N}\frac{U_k}{k^2}=h(N)+o(L(N)).}          \tag{7}
~~~

Indeed take $`x=N(\ln N)^5`$. The unit attaining $`h(N)`$ gives $`g(x)\le h(N)+a/(\ln N)^5`$. On the other hand (5) bounds $`g(N)-g(x)`$ by $`O(\lambda(N)\ln\ln N)=o(L(N))`$. This proves $`g(N)=h(N)+o(L(N))`$ and hence (7).

If $`M=27/4`$, then **on a set of whole blocks of natural density one**, uniformly for every index in each block and every eligible input,

~~~math
       \boxed{\displaystyle
            V\sim \frac{27}{4}k\lambda(k),\qquad
            K\sim \frac{27\ln2}{4a}k\lambda(k).}                     \tag{8}
~~~

Here the density again refers to the block index $`j`$. To prove this, $`g(x)\sim (9/4)L(x)`$ by the matching upper and lower bounds. Set $`f(s)=aD(e^s)/e_{e^s}`$ and $`\ell(s)=\lambda(e^s)`$. Then $`f\le M+o(1)`$ and by (5)

~~~math
              \int_Y^\infty (M-f(s))_+\ell(s)\,ds=o(Y\ell(Y)).
~~~

Indeed the integral without the positive part is $`M\int_Y^\infty\ell(s)\,ds-g(e^Y)`$, and the negative part contributes only $`o(Y\ell(Y))`$. Since $`\ell(2Y)\sim\ell(Y)/16`$, the set on $`[Y,2Y]`$ with $`f<(1-\delta)M`$ has length $`o(Y)`$ for every fixed $`\delta>0`$. By dyadic summation these sets have density zero on the full $`s`$ axis towards infinity.

The upper estimate $`U_k\le (M+o(1))e_k`$ holds uniformly by (6) with $`t`$ tending to one after the limit in $`k`$. For the lower estimate suppose some eligible choice at $`k`$ gives $`U_k<(1-\eta)M e_k`$ with $`0<\eta<1`$ fixed. Choose $`t>1`$ so close to one that $`t^2<2`$ and $`t^2(1-\eta/2)<1-\eta/4`$. Then (6) gives $`aD(k/t)\le(1-\eta/2)M e_k`$ for all sufficiently large such $`k`$. By monotonicity of $`D`$ and slow variation of $`\lambda`$, throughout $`k/t^2\le x\le k/t`$ we obtain $`f(\ln x)<(1-\eta/4)M`$. Each offending block thus gives an interval of length $`\ln t`$ on the $`s`$ axis. Taking one interval per offending block has overlap at most two since $`t^2<2`$. Their density-zero union implies that the offending blocks have natural density zero. Decreasing $`\eta`$ to zero by the same threshold argument as after (4) proves (8).

These are upper bounds on actual costs at selected inputs, together with a restriction on how failure could approach its lowest possible upper limit. The estimates do not give a strict saving below $`27/4`$ at every sufficiently large index, which would be sufficient for uniform growth.
