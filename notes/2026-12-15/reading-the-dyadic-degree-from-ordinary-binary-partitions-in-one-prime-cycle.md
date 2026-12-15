# Reading the dyadic degree from ordinary binary partitions in one prime cycle

At a nonzero residue $`x`$ modulo a prime $`p`$, write $`A_k(x)`$ for the sums of subsets of $`1,x,\ldots,x^{k-1}`$. Write $`A_k(x,y)`$ for the set of pairs of sums obtained by using **the same subset** at $`x`$ and $`y`$. The binary partition at $`x`$ records which labeled words give the same sum. Two partitions agree exactly when both projections of $`A_k(x,y)`$ preserve its size.

If two different nontorsion irreducible unit polynomials give identical partitions at arbitrarily large widths, their ordinary binary support at every width $`j`$ exceeds $`e^{0.608j}`$. At a prime, a short binary collision and a small intermediate support give a quantitative distinction between equal partitions and genuinely different algebraic sources. The distinction uses ordinary binary digits in every test. It gives an exact calculation of two integer generating-function coefficients and their minimizing degrees in one cyclic group per width. For the coefficient based on root squaring, the remaining sufficient estimate bounds the size of one class of multipliers at each power-of-two width.

## A separation theorem at the original prime

Fix integers $`w\ge4`$, $`\ell=\lceil\log_2(4w)\rceil`$, and $`1024w\ell^4\le k\le\log_2p`$. Put $`s=\lfloor k/(4\ell)\rfloor`$. Retain all $`x\in\mathbb F_p^\times`$ meeting three tests:

1. The multiplicative order is greater than $`2w^2`$.
2. $`|A_w(x)|<2^w`$.
3. $`|A_s(x)|^4\le2^s`$.

Each retained mark is a root of a unique noncyclotomic irreducible factor occurring at that mark in any of its nonzero signed returns of width $`w`$, normalized to be monic after removing any initial power of the variable. Its degree is below $`w`$ and its log Mahler measure is less than $`1/5`$. Two retained marks have identical length-$`k`$ partitions precisely when these factors agree. For genuinely different factors there is a quantitative lower bound:

~~~math
 \frac{|A_k(x,y)|}{\min(|A_k(x)|,|A_k(y)|)}\ge \exp\!\left(\frac{k}{2\ell^3}\right).
~~~

In particular the hypotheses allow $`k=\lfloor\log_2 p\rfloor`$. The theorem applies to every prime in its stated range. All its tests and its ratio are finite cyclic counts.

### Binary collisions for two different factors

For a monic squarefree integer polynomial $`F`$ of degree $`D`$ and nonzero constant coefficient, let $`Y_k(F)`$ count the binary sums in $`\mathbb Z[T]/(F)`$. For a product of two distinct irreducibles it counts the joint reading at their characteristic-zero roots. Define $`\Theta(a)=\sum_{j\in\mathbb Z}e^{-aj^2}`$ and $`f(H)=\ln\Theta(1)-\ln\Theta(e^{2H})`$. We use the uniform inequality

~~~math
                 \ln Y_k(F)\ge k f(\ln M(F)).
~~~

Indeed the collision probability of two independent fair words is the integral over the character torus of $`\mathbb Z[T]/(F)`$ of the product of $`\cos^2(t_j/2)`$ over the sites, where $`t_j`$ is the argument of the character at $`T^j`$. For $`|t|\le\pi`$, $`\cos^2(t/2)\le e^{-t^2/4}\le\Theta(1)^{-1}\sum_a e^{-a^2}e^{iat}`$. The second inequality is Poisson summation, pairing opposite translates using $`\cosh v\ge1`$. Integrating the majorant yields $`\Theta(1)^{-k}`$ times the Gaussian sum of the integer relation lattice. For $`k>D`$ each relation is $`FQ`$ with $`k-D`$ free integer coefficients. In the Gram–Schmidt orthogonalization of the shifts of $`F`$ each successive length is at least $`M(F)`$: subtracting earlier shifts gives $`F`$ times a monic real polynomial, and Jensen and Parseval give this lower bound. Sum out the integer cofactor coordinates in increasing order, using that a shifted Gaussian lattice sum attains its maximum at shift zero. This bounds the lattice sum by $`\Theta(M(F)^2)^{k-D}`$. If $`k\le D`$ there is only the zero relation. In both cases the inverse collision probability bounds $`Y_k(F)`$ from below as claimed. [Gaussian comparison and triangular lattice sum](../2026-12-12/optimizing-the-gaussian-bound-for-a-failure-of-digit-reversal.md#the-temperature-and-the-original-fair-word)

The function $`f`$ is increasing, $`f(0)=0`$, and $`f'(H)>3/4`$ for $`0\le H\le2/5`$. On $`0\le H\le1/5`$ it satisfies $`f'(H)>9/10`$. To check the constants put $`y=\pi^2 e^{-2H}`$. Poisson summation gives $`1-f'(H)=2y\sum_j j^2e^{-yj^2}/\Theta(y)`$. Bounding $`j^2\ge1+3(j-1)`$ for $`j\ge1`$ gives an upper bound of $`4y e^{-y}(1+e^{-3y})/(1-e^{-3y})^3`$. On the two intervals $`y>4.4`$ and $`y>6.6`$ respectively, giving the asserted inequalities.

### Lifting the two word lengths

A collision at width $`w`$ gives a signed polynomial after subtraction. Strip initial zeros and normalize its sign. It is monic with constant term of magnitude one. Choose any irreducible factor $`P`$ vanishing at $`x`$ modulo $`p`$. It is a unit polynomial of degree $`d<w`$ and satisfies $`H=\ln M(P)\le(\ln w)/2`$ by Parseval, Jensen and multiplicativity. A cyclotomic factor of conductor $`r`$ would give $`x^r=1`$ and $`r\le 2\varphi(r)^2<2w^2`$. For the totient inequality, the contribution of a prime power $`q^a`$ to $`r/\varphi(r)^2`$ is $`q^{2-a}/(q-1)^2`$, at most one except at $`q=2,a=1`$, where it equals two.

For a nonzero signed word difference $`V`$ of width $`j`$ not divisible by $`P`$, its resultant with $`P`$ is a nonzero integer of magnitude at most $`j^d e^{(j-1)H}`$. Vanishing also at $`x`$ would make this integer divisible by $`p`$. The parameter choice gives

~~~math
 \frac{w\ln(1+2k)}{k}\le\frac{1}{100\ell^3},\qquad s\ge\frac{k}{5\ell}.
~~~

For the first bound use monotonicity in $`k`$ and $`\ln(1+2048w\ell^4)\le10\ell`$ for $`\ell\ge4`$. At $`j=s`$ the log resultant divided by $`k`$ is at most $`1/(100\ell^3)+(\ln w)/(8\ell)<\ln2`$. Thus the entire length-$`s`$ binary partition lifts to $`P`$. Its support and $`f(1/5)>0.18>(\ln2)/4`$ imply $`H<1/5`$. At $`j=k`$ the same log resultant divided by $`k`$ is now at most $`1/(100\ell^3)+1/5<\ln2`$. The entire length-$`k`$ partition lifts as well.

Take factors $`P,Q`$ for two retained marks, allowing initially the same mark twice. Equal factors give identical partitions. For distinct factors put $`h=\min(\ln M(P),\ln M(Q))`$. The joint reading lifts to the product $`PQ`$, so its log size is at least $`k f(2h)\ge 3kh/2`$. The individual reading at the smaller measure has at most $`(1+2k)^w e^{kh}`$ values, by norm separation of distinct integer sums in the box of their conjugates. Their joint-to-smaller log ratio is therefore at least $`kh/2-w\ln(1+2k)`$. Voutier gives $`h>2/(\ln(3w))^3>2/\ell^3`$, proving the asserted separation. Applied to the same mark, this rules out distinct factors there and proves uniqueness. [Norm packing for ordinary sums](the-mahler-infimum-from-an-integer-generating-function-of-binary-relations.md#why-the-radius-gives-the-unrestricted-infimum) · [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

## One ordinary equal-sum pair identifies a whole class

Let $`V`$ be the retained marks. For $`x\in V`$ let $`V_x=\{y\in V:|A_k(y)|\ge|A_k(x)|\}`$. Among all pairs of binary words that agree at $`x`$, minimize the number of marks in $`V_x`$ where the pair still agrees. The minimum is **exactly the size of the binary partition class of $`x`$**, and the surviving marks in $`V_x`$ are exactly that class for every minimizing pair.

To prove this, sample two independent fair words conditioned to agree at $`x`$. For $`y\in V_x`$ with a different partition the chance of agreement also at $`y`$ is at most $`\exp(-k/(2\ell^3))`$. Indeed the proof of the joint lower bound gave the same upper bound $`\exp(-k f(2h))`$ for the joint collision probability. The single collision probability at $`x`$ is at least $`1/|A_k(x)|`$, and $`|A_k(x)|`$ is the smaller of the two supports. This gives exactly the same exponent as for the joint cardinality ratio. There are at most $`w3^w`$ marks in $`V`$, by counting all nonzero signed returns of width $`w`$ and their roots. Thus the probability that even one distinct class in $`V_x`$ survives is below one. Every member of the class at $`x`$ survives every sampled pair. This proves the deterministic minimization statement. Sampling one such conditional pair independently at each mark yields all the exact classes simultaneously except with probability at most $`(w3^w)^2\exp(-k/(2\ell^3))`$. The deterministic minimum is available when exact certification is needed.

## A positive binary growth rate for partitions shared by distinct factors

There is an absolute exponential bound even without imposing a small measure. Let $`P,Q`$ be two distinct monic irreducible nontorsion unit polynomials. If their binary partitions agree at arbitrarily large widths, then at **every** width $`j`$ the common support has at least $`(\sqrt\pi)^j`$ elements. A finite version is as follows. If their degrees are at most $`w`$ and their native partitions agree at one width $`k\ge1024w\ell^4`$, then

~~~math
              Y_k(P)=Y_k(Q)\ \ge\ (\sqrt\pi)^k(1+2k)^{-4w}.
~~~

This finite assertion applies in $`C_p`$ whenever the two width-$`k`$ partitions lift. In particular lifting holds without any preliminary support test if $`p>k^w w^{k/2}`$ and both labels divide signed words of width $`w`$.

Put $`b=(\ln\pi)/2`$. The function $`f`$ above is strictly concave on $`[0,\infty)`$ and $`f(2b)=b`$. Here are details for concavity. Put $`L(t)=\ln\Theta(e^t)`$ and let $`E_y`$ and $`\mathop{\rm Var}_y`$ refer to the probability proportional to $`e^{-y j^2}`$ on the integers. Then $`L'(\ln y)=-y E_y(j^2)`$. At $`y=\pi`$, Poisson summation gives $`E_\pi(j^2)=1/(4\pi)`$. On $`y\ge\pi`$, $`E_y(j^2)`$ decreases and $`\mathop{\rm Var}_y(j^2)\ge E_y(j^2)(1-E_y(j^2))`$ since $`j^4\ge j^2`$. Therefore $`d(y E_y(j^2))/dy=E_y(j^2)-y\mathop{\rm Var}_y(j^2)<0`$. This gives $`L''>0`$ on the upper half, and the reflection $`y\mapsto\pi^2/y`$ in Poisson summation gives the same on the lower half. Thus $`f(H)=L(0)-L(2H)`$ is strictly concave. At $`2b`$ the evaluation reduces to $`\Theta(1)=\sqrt\pi\,\Theta(\pi^2)`$.

Write $`h=\min(\ln M(P),\ln M(Q))`$. At any common width the joint reading modulo $`PQ`$ has the same support, so the estimates above imply

~~~math
 k f(2h)\le \ln Y_k(P)\le kh+w\ln(1+2k).
~~~

If such widths are unbounded, $`f(2h)\le h`$. Strict concavity and the equality at $`h=0,b`$ force $`h\ge b`$. Restricting longer partitions to prefixes gives equality at every fixed width, and the joint lower bound there gives the asserted exponential growth.

For the finite claim write $`v=w\ln(1+2k)/k`$. The earlier derivative bound gives $`f(2h)-h\ge h/2`$ up to $`h=1/5`$. By Voutier's floor this exceeds $`v`$ in that range. On $`[1/5,b]`$, the chord from $`1/5`$ to $`b`$ gives $`f(2h)-h\ge(b-h)/4`$, using $`b<0.6`$ and $`f(2/5)-1/5>0.1`$. Hence equality of the partitions forces $`h\ge b-4v`$. When $`h\le b`$ we have $`f(2h)\ge h`$, and when $`h\ge b`$ monotonicity gives $`f(2h)\ge b`$. In both cases the joint lower bound proves the finite result.

The same argument gives a concrete improvement to the base $`\sqrt\pi`$. Under the finite hypotheses above, $`\ln Y_k(P)/k>0.608`$ (base greater than $`1.836`$). For persistent equality the same bound holds at every width. In the Gaussian proof take $`a=7/8`$ in place of one. Integrating $`\tan u\ge u+u^3/3`$ shows $`\ln\cos^2(t/2)\le-t^2/4-t^4/96`$. The normalized Gaussian Fourier series at $`a`$ is at least $`e^{-t^2/(4a)}`$. The maximum of $`t^2/28-t^4/96`$ is $`3/98`$. Consequently the joint log support per position is at least

~~~math
           \ln\Theta(7/8)-\ln\Theta((7/8)e^{4h})-3/98.
~~~

In the finite case $`v\le1/6400`$ and the preceding proof gives $`h\ge b-4v`$, so $`(7/8)e^{4h}\ge(7/8)\pi^2 e^{-0.0025}>8.60`$. In the persistent case we already have $`h\ge b`$. Poisson summation bounds $`\ln\Theta(7/8)`$ below by $`\tfrac12\ln(8\pi/7)`$, and $`\Theta(8.60)\le1+2e^{-8.60}/(1-e^{-25.8})`$. Substitution gives the stated exponent at every width where the joint and common individual supports coincide.

## A finite cyclic calculation of the dyadic coefficient

Fix $`m\ge100000`$. Take $`w=8m\lceil\log_2(4m)\rceil`$, $`\ell`$ as above and $`k=1024w\ell^4`$. Choose the first prime $`p>\max(2^k,(4w)^{4w^2})`$ at which every monic signed polynomial of degree below $`w`$ with constant term $`1`$ or $`-1`$ splits into linear factors. These are finite tests. Chebotarev applied to their common splitting field ensures termination. This prime is chosen before any word counts or minimization. Its size can make the calculation impractical. [Completely split primes in a finite Galois field](https://arxiv.org/pdf/1810.13363#page=4)

Retain the marks in the first section. Group them by their ordinary binary partitions, or equivalently by testing the joint support against the smaller support. Each class $`E`$ is now the entire set of $`d=|E|`$ distinct prime-field roots of its associated polynomial $`P`$. Indeed the discriminant is nonzero modulo $`p`$ since $`|\mathop{\rm disc} P|\le d^d M(P)^{2(d-1)}`$ by Hadamard on the Vandermonde matrix. At any root of a nontorsion $`P`$ an order $`r\le2w^2`$ would imply $`p\mid N(\alpha^r-1)`$, whose nonzero magnitude is at most $`2^w M(P)^{2w^2}<p`$. The resultant bounds then give the same two binary partitions and tests at all these roots.

For each class of size $`d\le m`$, form the polynomial over the prime field and its score

~~~math
 B_{E,m}(Z)=\prod_{x\in E}(Z-x^m),\qquad S_m(E)=2^d\sum_{j=0}^d\left|\langle[Z^j]B_{E,m}\rangle_p\right|,
~~~

where the brackets mean the centered integer representative. Repeated $`m`$-th powers retain their multiplicities. Then $`\min_E S_m(E)=G_m`$, the minimum of $`2^{\deg P}`$ times the coefficient one-norm of $`P^{[m]}`$ over all monic irreducible nontorsion units. The least minimizing class size is its least minimizing degree **exactly**. Thus it suffices that, for some fixed $`A`$, at every sufficiently large dyadic $`m`$ one lowest-score class has at most $`A m/(\ln m)^4`$ members. The degree criterion gives an explicit positive Mahler gap from an explicit $`A`$ and onset. The unrestricted class-size bound is open. [Dyadic inequality and explicit certificate for the root-squaring series](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

To verify the equality, a winner for $`G_m`$ has $`d\le m`$ and $`H<0.163`$ by the degree-ten competitor, which gives $`\ln G_m\le m\ln(1.1763)+20\ln2`$. These two inequalities also hold for any winner of the shift Gram determinant minimum $`C_m`$ below. At width $`w`$, $`d\ln(1+2w)\le w/4`$, so the binary-count upper bound forces a collision. Consequently $`P`$ divides a signed host from the splitting test. At width $`s`$, $`d\ln(1+2s)/s\le1/(20\ell^2)`$, so $`H+d\ln(1+2s)/s<(\ln2)/4`$ here. All roots survive. Conversely every retained class has a genuine unit source. Its powered coefficients have magnitudes at most $`2^w M(P)^m<p/2`$, so the centered representatives are the exact integers.

## Reading the shift Gram determinant from ordinary second moments

On the same prime, take a class $`E=\{x_1,\ldots,x_d\}`$ of size $`d\le m/2`$. Define $`T_j(E)`$ to be the $`d`$ by $`d`$ matrix with entries $`\sum_{a=0}^{j-1}(x_u x_v)^a`$ in the prime field. These are the joint second moments of the centered sign readings $`\sum_{a<j}(2b_a-1)x_u^a`$ and $`\sum_{a<j}(2b_a-1)x_v^a`$ under uniformly chosen binary words.

The ordinary integer representative in $`[0,p)`$ of $`\det T_m(E)/\det T_d(E)`$ is the exact shift Gram determinant $`K_m(P)`$. Indeed the monic remainder map in the power basis has matrix $`B`$ with first block $`I_d`$. The evaluation matrix at $`E`$ is $`VB`$ modulo $`p`$, where $`V`$ is the invertible Vandermonde matrix. Thus the quotient equals $`\det(BB^{\mathsf T})`$ modulo $`p`$, and the same integer is the shift Gram determinant by complementary minors. The upper bound $`K_m(P)\le m^d M(P)^{2m-2}<p`$ gives the unique lift. Taking the minimum over these classes gives $`C_m`$ and the least minimizing class size gives $`t_m`$ for the Gram series. This uses the proved removal of the signed-host restriction on the Gram minimum for $`m\ge100000`$. [Complementary minors and the unrestricted minimum](the-mahler-infimum-from-an-integer-generating-function-of-binary-relations.md#why-the-coefficient-ratios-decrease-after-a-specified-index)

A small independent check at $`p=26029`$ uses the exact width-four binary partitions of all residues with a width-four collision and order above 18. There are two classes of size two and twelve of size three. Their moment determinants at widths six and seven give minima 16 and 32, both at degree three. All signed factors through degree three split at this prime and the calculation checks each partition against the corresponding factor. This example verifies the finite formulas directly at shorter widths; the uniform guarantees above start at $`m=100000`$. [Exact cyclic computation](verify_cyclic_partition_determinants.py)
