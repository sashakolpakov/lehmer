# How coloring successive differences bounds ordinary binary sums

Let $x$ be nonzero in an odd prime field. Let $A=S_m(x^2)$ be the endpoints of the binary word on the even positions, put $K=|A|$, and let $Y=|S_{2m}(x)|=|A+xA|$. On the nonzero differences $`D=(A-A)\setminus\{0\}`$ identify $d$ with $-d$. Join $[d]$ to $[xd]$ whenever both occur. Color these difference classes with two colors so that adjacent classes have opposite colors. Draw a graph $G$ on $A$, joining $a$ to $b$ when $[a-b]$ has the first color. Its complement uses the other color.

For **every** such coloring the Lovász theta numbers satisfy

```math
  \frac{K}{\sqrt Y}\le
  \min\{\vartheta(G),\vartheta(\bar G)\}
  \le\max\{\vartheta(G),\vartheta(\bar G)\}\le\sqrt Y .
```

Thus a feasible semidefinite matrix for either graph certifies a lower bound on the ordinary binary support. The coloring can depend on the actual even-lane differences. At the natural width for $p=257$, one such coloring gives $Y\ge100$ while both theta numbers for the quadratic-character coloring are at most five.

## The two copies of the same semidefinite matrix

Use the convention that $\vartheta(G)$ maximizes the sum of all entries of a real positive semidefinite matrix $X$ with trace one and $X_{ab}=0$ on edges. Factor $X$ as the Gram matrix of vectors $v_a$. To each pair $(a,b)$ assign $v_a\otimes v_b$. Distinct pairs with the same value of $a+xb$ have both coordinates different. Their differences obey $[a-a']=[x(b-b')]$, so precisely one coordinate pair is an edge of $G$. The two assigned tensors are orthogonal. Consequently

```math
 \left\|\sum_{a,b}v_a\otimes v_b\right\|^2
 \le Y\sum_{s\in A+xA}
       \left\|\sum_{a+xb=s}v_a\otimes v_b\right\|^2
 =Y\sum_{a,b}\|v_a\|^2\|v_b\|^2=Y.
```

The left-hand side is the square of the objective. Interchanging the two colors gives the other upper bound. For the lower bound, $\vartheta(G)\vartheta(\bar G)\ge K$. Indeed the diagonal is independent in the strong product of $G$ and $\bar G$. Theta bounds the independence number above and multiplies on strong products. [Knuth's survey on the Lovász theta number](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v1i1a1)

## A stronger semidefinite test using cancellation

Allow any real positive semidefinite $X$ indexed by $A$ with trace one. For each field element $d$ put $R_X(d)=\sum_{a-b=d}X_{ab}$. Thus $R_X(0)=1$ and $R_X(-d)=R_X(d)$. For every such matrix,

```math
             \left(\sum_{a,b} X_{ab}\right)^2
             \le Y\sum_{d\in\mathbb F_p}R_X(d)R_X(xd).
```

Indeed apply the same vector Cauchy inequality and expand the sum of squared norms over the fibers. The two pair differences in each resulting term satisfy $a-a'=-x(b-b')$. Grouping first by $b-b'=d$ gives the right side. Equivalently the last sum is the average of $P(t)P(xt)$ over the field, where $`P(t)=\|\sum_{a\in A}e^{2\pi i ta/p}v_a\|^2`$.

For any admissible coloring require only $R_X(d)=0$ on every difference of the first color. This is one linear constraint per unsigned difference. It contains every matrix feasible for $\vartheta(G)$, and the sum on the right then equals one because each nonzero product has a forbidden factor. The relaxed optimum satisfies the same upper bound $\sqrt Y$. The square-root asymptotics below therefore hold for the two relaxed optima as well. More generally one may allow nonzero correlations at both $d$ and $xd$ and use the displayed inequality with the actual sum.

The relaxation can improve the certificate even with the coloring fixed. At $p=109$, $x=8$ and natural width six the three even sites have the seven endpoints $A=(0,1,18,19,63,64,65)$. The square-difference graph has a clique cover with parts $`\{0,1,64\}`$, $`\{18,63\}`$ and $`\{19,65\}`$, so its theta number is at most three. In that order on $A$ let $w=(1,1,1,1,1,-1,1)$ and take $X=ww^{\mathsf T}/7$. All nonzero square differences present are $\pm1,\pm45,\pm46$. The correlations vanish at all six. The objective is $25/7$, giving $Y\ge\lceil625/49\rceil=13$ from this choice of color and this matrix. [Integer check of the cancellations](verify_successive_difference_coloring.py)

## Choosing the colors from the ratios

Multiplication by $x$ on nonzero unsigned field elements is a permutation with cycles of length $`L=\mathop{\mathrm{ord}}_p(x)/\gcd(2,\mathop{\mathrm{ord}}_p(x))`$. Restricting the cycles to the differences present in $A$ gives paths, isolated vertices and complete cycles. A coloring exists precisely when the restriction contains no complete odd cycle, counting a loop as an odd cycle. Each connected component can swap its two colors independently. In particular $|D|/2<L$ suffices even when $x$ is a square. For $p\equiv1\pmod4$ and $x$ a nonsquare, the Legendre symbol is one choice. On a pair of points in any monochromatic subset $B\subset A$ the differences all have the same color, so the $|B|^2$ values of $b+xb'$ are distinct.

For a fixed Salem number $1<\lambda\le\sqrt2$ write $H=\ln\lambda$. Take degree-one reductions $x$ of order above $p^{1/3}$ and width $N=2\lfloor(\log_2p)/2\rfloor$. The longest successive-power run in the signed even-lane differences is at most $N+O_\lambda(\ln(2N))$ for all sufficiently large $p$. A complete unsigned cycle would permit a signed run of arbitrary length since $D=-D$. Thus all components are paths or isolated vertices. The real gap bound at $\lambda^2\le2$, the native box bound and norm transfer give $NH-O_\lambda(1)\le\ln K\le\ln Y\le NH+O_\lambda(\ln(2N))$. The displayed theta interval therefore gives, simultaneously for **all** difference colorings,

```math
 \ln\vartheta(G)=\tfrac12 NH+O_\lambda(\ln(2N)),\qquad
 \ln\vartheta(\bar G)=\tfrac12 NH+O_\lambda(\ln(2N)).
```

The same argument applies to nontorsion units $\beta$ with $H=\ln M(\beta)\to0$, $\mathbb Q(\beta^2)=\mathbb Q(\beta)$ and $d\ln(2N)=o(NH)$ for $d=\deg\beta$. For the same high-order degree-one reductions the signed runs are finite, $\ln K\ge NH(1-Ce^{-c/H})$ and $\ln Y\le NH+O(d\ln(2N))$. Consequently both log theta numbers equal $(1/2+o(1))NH$ uniformly over the admissible colorings. The existence of such a sequence of units is precisely where a uniform Mahler bound matters. These estimates give no absolute positive lower bound on $H$. [Native support, signed run and transfer estimates](how-long-consecutive-multiples-stay-in-the-signed-even-lane.md)

## A certificate at the natural width

Take $p=257$, $x=3$ of order $256$ and $m=4$. Then $K=16$. There are 39 unsigned nonzero differences making up 28 components. Both colors of the Legendre graph have clique number four and admit a proper coloring with five colors. The sandwich theorem therefore bounds the squares of both Legendre theta numbers by 25. Inside its complement, the five vertices $10,39,82,90,224$ induce a pentagon. The vertices $9,40$ are isolated in this seven-vertex induced subgraph. The theta number of a pentagon is $\sqrt5$, theta adds on disjoint unions, and extension by zeros preserves primal feasibility. Thus the Legendre graph already certifies $Y\ge\lceil(2+\sqrt5)^2\rceil=18$, improving the clique certificate of 16. [Lovász's pentagon calculation and the theta identities](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v1i1a1)

The ten lane endpoints

```math
             0,1,10,39,48,49,81,82,91,215
```

have the following stronger property. In each of the 28 difference components their pair differences only occupy one of the two parity classes. Choosing this class to be the first color gives a clique of size ten and certifies $Y\ge100$. Exhaustion of the 11-point subsets shows that ten is maximal for such a monochromatic certificate over all admissible colorings. Direct enumeration gives $Y=185$. The verifier checks the graphs, the five-color partitions, the component parities and the 100 distinct sums using integer arithmetic. [Exact finite verification](verify_successive_difference_coloring.py)
