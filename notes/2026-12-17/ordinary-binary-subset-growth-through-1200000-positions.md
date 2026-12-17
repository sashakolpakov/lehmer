# Ordinary binary subset growth through 1,200,000 positions

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y_n(x)`$ for the number of distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$. Then

~~~math
            n\le1\,200\,000\quad\Longrightarrow\quad Y_n(x)>e^{n/55}.
~~~

There is also an unconditional exclusion for the actual score minima. At every width $`r\le5500`$, every polynomial realizing $`G_r=\min_P 2^{\deg P}\|P^{[r]}\|_1`$ has $`\ln M(P)>3/160`$. In particular, a unit below this threshold cannot cause a missing bit at the first level-31 sample $`r=4096`$. The proof combines a bound uniform in the signature of the trace field with a support estimate that retains each complete or incomplete row of the binary word. [Previous range of 300,000 positions](ordinary-cyclic-subset-growth-through-three-hundred-thousand-positions.md) · [Level-31 score bits](forty-six-binary-digits-of-the-score-ratios-away-from-31.md)

## A height estimate in every signature

Let $`\alpha`$ be a nontorsion unit of degree $`d`$ with $`H=\ln M(\alpha)\le H_0=3/160`$. Passing to relative norms gives a unit of degree $`k\le d`$ and log measure $`H'\le H`$ whose distinct conjugates have no root-of-unity quotient. Smyth's bound and the reciprocal census through degree 54 imply that it is reciprocal of even degree $`k\ge56`$. We show

~~~math
        k>1180,\qquad H>0.04914-0.004296\ln d.                 \tag{1}
~~~

Use the confluent determinant for the following powers and multiplicities.

~~~math
 \begin{aligned}
 j&=(1,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67),
 \\ m_j&=(62,2,5,8,9,10,10,10,9,9,8,7,7,6,4,3,2,1).
 \end{aligned}
~~~

Put $`m=m_1`$, $`T=\sum m_j=172`$, $`U=\sum j m_j=3186`$, $`V=\sum m_j^2=4708`$, $`B=V/(2TU)`$, $`L=2m^2/(TU)`$ and $`N=kT`$. With $`c`$ the number of complex places of the trace field put $`z=c/k`$. Poitou's estimate gives lower log root discriminant $`3.795-3.46z-30.16/k`$. The baseline log-measure bound is

~~~math
 H'\ge A_0-B\ln k-3.46Bz-30.16B/k,\qquad
 A_0=\frac{2m\sum_jm_j\ln j+V(3.795-\ln T)+\sum_j C(m_j)}{2TU},
~~~

where $`C(b)=\sum_{i=0}^{b-1}\ln((2i+1)(i!\binom{2i}{i})^2)`$. At $`j=1`$, pairing columns with the same angle improves the bound, when $`c>0`$, by at least

~~~math
 \frac{c}{NU}\left(2\ell_m-\ell_{2m}-2m^2\ln(2\sinh(H_0/(2c)))\right),
 \qquad \ell_b=\sum_{i=0}^{b-1}\ln\left(\frac{(i!)^2}{(2i)!}\binom{N+i}{2i+1}\right).
~~~

Indeed the estimate holds first with $`H'`$ in the argument of the hyperbolic sine, and the correction decreases as that argument increases. [Relative norm descent and applicability of the census](ordinary-cyclic-subset-growth-through-three-hundred-thousand-positions.md#a-single-height-bound) · [Mixed-signature determinant, equations (1) and (3)](../2026-12-14/the-exact-cubic-logarithmic-gram-margin-in-all-signatures.md#pairing-columns-with-the-same-angle)

Expanding the binomial gives $`\ell_b=b^2\ln N-C(b)+E_b`$, with $`E_b=\sum_{i=0}^{b-1}\sum_{v=1}^i\ln(1-v^2/N^2)`$. Its successive increments decrease, so $`2E_m-E_{2m}\ge0`$. Also $`2\sinh(H_0/(2c))\le(H_0/c)e^{0.01}`$ for $`c\ge1`$. Put

~~~math
 E=\frac{C(2m)-2C(m)}{2m^2}-\ln(TH_0)-0.01 .
~~~

The correction is at least $`Lz(\ln z+E)`$, with the continuous value zero at $`z=0`$. The minimum of $`Lz(\ln z+E)-3.46Bz`$ on nonnegative reals is $`-L\exp(3.46B/L-E-1)`$. Substituting the fixed profile therefore gives

~~~math
 H'\ >\ 0.04927-0.004296\ln k-0.13/k .
~~~

The right side decreases for $`k\ge56`$ and exceeds $`H_0`$ at 1180, proving (1). For the score exclusion, the degree-ten benchmark gives $`\ln G_r\le20\ln2+0.163r`$. A winner with $`H\le H_0`$ would instead give $`\ln G_r\ge d\ln2+rH`$. The difference between this lower bound using (1) and the benchmark upper bound is positive for $`d\ge1180`$, $`1\le r\le5500`$. It increases in $`d`$ on this range, and at $`d=1180`$ its minimum occurs at $`r=5500`$ and exceeds ten. [Benchmark measure and score bounds](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure)

## Retaining the support in the shorter rows

For a nontorsion unit $`\alpha`$ of degree $`d`$, choose any positive integer $`u`$ with $`ud\le n`$. There is a stride $`g=ue`$ with $`e=[\mathbb Q(\alpha):\mathbb Q(\alpha^g)]`$. Put $`\beta=\alpha^g`$, so $`b=d/e`$ is its degree and $`\ln M(\beta)=uH`$. If $`Y_l(\beta)\ge e^{l A}`$ for every $`l\ge0`$ and $`A\ge0`$, then

~~~math
       \ln Y_n(\alpha)\ge\frac{n}{u}A+d\ln(1+(u-1)e^{-A}).       \tag{2}
~~~

Take all $`g`$ rows of stride $`g`$, of lengths $`\lfloor n/g\rfloor`$ or $`\lceil n/g\rceil`$. Group consecutive row residues into $`u`$ packets of $`e`$ rows. Let $`n_j`$ count the positions in packet $`j`$, so $`\sum n_j=n`$. Its row directions are independent over $`\mathbb Q(\beta)`$, giving at least $`e^{A n_j}`$ packet endpoints. In every row, the first $`b`$ sites exist by $`n\ge ud`$. Together these sites form the binary cube of a basis of the packet lattice. After reserving that cube there are still at least $`e^{A(n_j-d)}`$ endpoints, since each shortened row is an ordinary word multiplied by a nonzero power.

Start with the entire packet of largest $`n_i`$. On adding any other packet, the lattice form of Brunn–Minkowski increases the $`d`$th root of the running cardinality by at least $`e^{A(n_j-d)/d}`$, using its reserved cube and the shortened rows. The resulting lower bound is at least $`[1+(u-1)e^{-A}]u^{-1}\sum_j e^{An_j/d}`$, since the largest summand had coefficient one. The arithmetic-geometric mean inequality proves (2). [Stride construction and lattice Brunn–Minkowski inequality](../2026-12-12/how-much-finite-binary-growth-exceeds-the-mahler-term-across-power-rows.md#combining-packets-on-the-original-positions)

## The finite prime-field estimate

Suppose an eligible input satisfies $`Y_n(x)\le e^{n/55}`$. The fixed-scale inverse gives a nontorsion unit of degree $`d<n/316`$, log measure $`H<H_0`$, and $`n^{-1}\ln Y_n(\alpha)\le s=1/55+10^{-7}`$. For $`n\le1\,200\,000`$ we have $`d<3798`$, and (1) gives $`H>0.0135`$. Apply (2) with $`u=9`$ and

~~~math
             A=A(H)=v/2+v^2/12,\qquad v=1-e^{-18H} .
~~~

This is an all-width support rate at $`\beta`$. The finite determinant entropy bound gives the rate $`\psi(\sqrt v)`$ at log measure $`9H`$, since every monic multiple of the minimal polynomial has coefficient two-norm at least its Mahler measure. The first two terms of the positive Taylor series of $`\psi(\sqrt v)`$ give the stated $`A`$. [Marked unit and the constant 316](ordinary-subset-growth-far-beyond-one-certified-score-width.md#the-degree-available-at-an-input-with-small-support) · [Finite determinant entropy bound](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md)

On $`[0.0135,H_0]`$ one has $`A(H)/9>0.00146+0.8109H`$ by concavity and the two endpoint checks. Indeed the derivative of $`A(H)/9`$ is $`e^{-18H}(1+v/3)`$, decreasing on the interval. Also $`\ln(1+8e^{-A(H_0)})>2.064`$. Hence (1) and (2) require

~~~math
       s>0.00146+0.8109(0.04914-0.004296\ln d)+2.064d/1\,200\,000 .
~~~

Use $`\ln d\le\ln2040+d/2040-1`$. The coefficient of $`d`$ on the right is positive. Its constant term exceeds $`0.01824>s`$, a contradiction. This proves the finite range. A width-independent positive rate at all eligible primes remains open.

The following interval calculations certify the numerical comparisons. All decimals in the proof specify rational bounds.

```python
from math import comb, factorial
from flint import arb, ctx

ctx.prec = 160
powers = (1, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67)
counts = (62, 2, 5, 8, 9, 10, 10, 10, 9, 9, 8, 7, 7, 6, 4, 3, 2, 1)
t = sum(counts)
u = sum(j*r for j, r in zip(powers, counts))
v = sum(r*r for r in counts)
assert (t, u, v) == (172, 3186, 4708)
m = counts[0]
b = arb(v)/(2*t*u)
ell = arb(2*m*m)/(t*u)
h0 = arb(3)/160

def grid_constant(r):
    return sum(arb((2*i+1)*(factorial(i)*comb(2*i, i))**2).log() for i in range(r))

fermat = 2*m*sum(r*arb(j).log() for j, r in zip(powers, counts))
a0 = (fermat + v*(arb('3.795')-arb(t).log()) + sum(map(grid_constant, counts)))/(2*t*u)
e = (grid_constant(2*m)-2*grid_constant(m))/(2*m*m) - (t*h0).log() - arb('0.01')
assert a0 - ell*(arb('3.46')*b/ell-e-1).exp() > arb('0.04927')
assert b < arb('0.004296') and arb('30.16')*b < arb('0.13')
assert arb('0.04927')-arb('0.004296')*arb(1180).log()-arb('0.13')/1180 > h0
assert arb('0.04927')-arb('0.13')/1180 > arb('0.04914')
assert arb('0.04914')-arb('0.004296')*arb(3798).log() > arb('0.0135')
assert arb('0.163').exp() > arb(11763)/10000
assert arb(2).log()-5500*arb('0.004296')/1180 > 0
assert 1160*arb(2).log()+5500*(arb('0.04914')-arb('0.004296')*arb(1180).log()-arb('0.163')) > 10

def row_rate(h):
    z = -(-18*h).expm1()
    return z/2+z*z/12

for h in (arb('0.0135'), h0):
    assert row_rate(h)/9 > arb('0.00146')+arb('0.8109')*h
assert (1+8*(-row_rate(h0)).exp()).log() > arb('2.064')
slope = arb('0.8109')*arb('0.004296')
assert arb('2.064')/1200000 > slope/2040
assert arb('0.00146')+arb('0.8109')*arb('0.04914')-slope*(arb(2040).log()-1) > arb('0.01824')
assert arb('0.01824') > arb(1)/55+arb('0.0000001')
```
