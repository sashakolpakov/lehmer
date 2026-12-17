# Ordinary binary subset growth through 1,800,000 positions

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y_n(x)`$ for the number of distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$. Then

~~~math
                 n\le1\,800\,000\quad\Longrightarrow\quad Y_n(x)>e^{n/55}.
~~~

The preceding bound covered 1,200,000 positions. The improvement comes from retaining the entropy of the first seven power bases in each row. One inequality covers the full range of degrees and primes. [Earlier range and the unequal-row bound](ordinary-binary-subset-growth-through-1200000-positions.md)

## The entropy retained in each row

Let $`\alpha`$ be an algebraic unit of degree $`d`$. For positive integers $`u,k`$ take $`n\ge (k+1)ud`$. Choose a stride $`g=ue`$ with $`\beta=\alpha^g`$, $`e=[\mathbb Q(\alpha):\mathbb Q(\beta)]`$, and put $`b=d/e`$. Denote by $`F_l`$ the Shannon entropy in nats of the fair binary sum of the first $`l`$ powers of $`\beta`$. For any $`A\ge0`$ satisfying $`F_l\ge lA`$ at every width,

~~~math
 \begin{aligned}
  B_k&=\ln\left(\frac{4^k}{\binom{2k}{k}}\right),
  \\ \ln Y_n(\alpha)&\ge\frac nu A+
        d\left[\ln(1+(u-1)e^{-A})+B_k-kA\right].
 \end{aligned} \tag{1}
~~~

Indeed, take the first $`kb`$ positions in the row. Each block of $`b`$ consecutive positions is a basis of $`\mathbb Z[\beta]`$ because $`\beta`$ is a unit. Character orthogonality on the dual torus writes the collision probability as the integral of the product of the squared characteristic functions of the $`k`$ blocks. Apply Hölder with exponent $`k`$. In basis coordinates for any one block, the $`k`$th moment of its squared characteristic function equals

~~~math
     \left(\int_0^1\cos^{2k}(\pi t)\,dt\right)^b
                  =\left(4^{-k}\binom{2k}{k}\right)^b .
~~~

Hence $`F_{kb}\ge bB_k`$ since Shannon entropy is at least minus the logarithm of collision probability. The increment $`F_{l+1}-F_l`$ is the mutual information between the first bit and the full sum. Conditioning on the first bit leaves a translated and rescaled word of length $`l`$. Adding another independent bit at the other end can only decrease that mutual information. Thus the increments decrease to $`\lim_{l\to\infty}F_l/l\ge A`$. At every $`l\ge kb`$ this yields

~~~math
                      F_l\ge lA+b(B_k-kA).
~~~

Group the $`g`$ rows into $`u`$ packets of $`e`$ consecutive residue classes. If packet $`j`$ has $`n_j`$ sites, its support size is at least $`\exp(An_j+d(B_k-kA))`$ by linear independence of its directions over $`\mathbb Q(\beta)`$. Reserve the binary cube of the first $`b`$ positions in each row of the packet. Every shortened row still has at least $`kb`$ sites because $`n\ge(k+1)ud`$. Its remaining packet support therefore has size at least $`\exp(A(n_j-d)+d(B_k-kA))`$. Start with a full packet of largest $`n_j`$. On adding each further packet, the lattice Brunn–Minkowski inequality adds at least the $`d`$th root of its remaining support size to the $`d`$th root of the running support size. Every summand has the common factor $`e^{B_k-kA}`$. The arithmetic-geometric mean bound on the packet lengths now gives (1) as in the unequal-row estimate. [Packet lattices and the unequal-row summation](ordinary-binary-subset-growth-through-1200000-positions.md#retaining-the-support-in-the-shorter-rows)

## A single degree estimate

Suppose $`Y_n(x)\le e^{n/55}`$. The fixed-scale inverse and the signature-uniform height estimate give a nontorsion algebraic unit $`\alpha`$ of degree $`d<n/316`$ satisfying

~~~math
  H_d=0.04914-t\ln d < H=\ln M(\alpha)\lt H_0=3/160,\qquad
  \frac1n\ln Y_n(\alpha)\le s=1/55+10^{-7},\qquad t=0.004296 .
~~~

For $`N=1\,800\,000`$ and $`n\le N`$ this gives $`d<5697`$ and $`H>0.0119`$. All decimals specify rational constants. [Fixed-scale inverse](ordinary-subset-growth-far-beyond-one-certified-score-width.md#the-degree-available-at-an-input-with-small-support) · [Uniform height estimate](ordinary-binary-subset-growth-through-1200000-positions.md#a-height-estimate-in-every-signature)

Take $`u=5`$ and $`k=7`$ in (1), which requires only $`40d\le n`$. Since $`\ln M(\beta)=5H`$, the maximum-atom estimate applied at every width gives $`F_l/l\ge \psi(\sqrt v)\ge A`$ for $`l\ge1`$, with

~~~math
         v=1-e^{-10H},\qquad A=v/2+v^2/12+v^3/30 .
~~~

The last bound retains the first three terms of the positive series for $`\psi`$. [All-width maximum-atom estimate and series](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md)

The derivative of $`A/5`$ in $`H`$ is $`(1-v)(1+v/3+v^2/5)`$, decreasing from one. Thus $`A\le5H`$, and the two endpoint checks give $`A/5>q+aH`$ throughout $`[0.0119,H_0]`$, for $`q=0.000703`$, $`a=0.902`$. Convexity gives $`\ln(1+4e^{-A})\ge\ln5-4A/5`$. With $`C=\ln(5\cdot 16384/3432)`$, the bracket in (1) is at least $`C-39H>0`$. Replacing $`n`$ by $`N`$ in this positive term gives

~~~math
           s>q+aH+\frac dN(C-39H)>f(d),\qquad
           f(d)=q+aH_d+\frac dN(C-39H_d).
~~~

The second inequality uses $`a-39d/N>a-39/316>0`$. For real $`d>0`$ one has $`f''(d)=at/d^2+39t/(Nd)>0`$. At $`D=2550`$ the slope of the tangent is positive, and its intercept satisfies

~~~math
                f(D)-Df'(D)=q+a(H_D+t)-39tD/N>0.01827>s .
~~~

The entire positive degree axis therefore satisfies $`f(d)>s`$, contradicting the upper bound. A positive rate for unbounded $`n`$ remains open.

The following Arb interval calculations certify the endpoint and tangent comparisons.

```python
from math import comb
from flint import arb, ctx

ctx.prec = 160
n = 1800000
t = arb('0.004296')
q, a = arb('0.000703'), arb('0.902')
low, high = arb('0.0119'), arb(3)/160
c = (arb(5)*4**7/comb(14, 7)).log()

def height(d):
    return arb('0.04914')-t*arb(d).log()

def rate(h):
    v = -(-10*h).expm1()
    return v/2+v**2/12+v**3/30

assert n < 316*5697 and height(5697) > low
assert comb(14, 7) == 3432
assert all(rate(h)/5 > q+a*h for h in (low, high))
assert c > 39*high and 316*a > 39
d = 2550
slope = -a*t/d+(c-39*height(d)+39*t)/n
intercept = q+a*(height(d)+t)-39*t*d/n
assert slope > 0 and intercept > arb('0.01827')
assert arb('0.01827') > arb(1)/55+arb('0.0000001')
```
