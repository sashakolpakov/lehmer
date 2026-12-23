# Directions and the discriminant of the power order

## A loss in the number of rich directions

Use an $n$-bit prime $p$, a multiplier $x$ of order at least $n$ and its binary sums

~~~math
  A=\sum_{i=0}^{n-1}\{0,x^i\},\quad S=\ln|A|,\quad s=S/n,\quad
  Z=2S-\ln|A+x^nA|,\quad \varepsilon=Z/\ln(1/s).
~~~

Assume $s$ sufficiently small. Take the common marked factor $P$ and unit $\alpha$ of the [simultaneous lift (2), (8)](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md#one-field-for-every-small-dilate), and put

~~~math
   K=\mathbb Q(\alpha),\quad O=\mathbb Z[\alpha],\quad
   d=\deg P,\quad \Delta=|\mathop{\mathrm{disc}}P|,\quad D=d\ln(2d).
~~~

Thus $`H_K(\alpha)\le s`$ in the unnormalized field height, $d\ll s^{1/3} \varepsilon$, and $\ln\Delta\le d\ln d+2(d-1)s$ by Hadamard on the Vandermonde matrix. We use the discriminant of the **power order**, which need not be maximal.

For $0\le T\le S-C\varepsilon$ with an absolute $C$ sufficiently large, count

~~~math
   N(T)=\#\{y\in\mathbb F_p^\times:
                \max_z |A\cap(z+yA)|\ge\exp(S-T)\}.
~~~

There is an absolute $c>0$ such that

~~~math
 \boxed{\displaystyle
    \ln(1+N(T))\le 2T-c\frac{T\ln\Delta}{T+D}
             +O\left(\varepsilon+d\ln(2+T/d)+\sqrt{dT/\ln(2d)}\right).}          \tag{1}
~~~

In particular, for $\varepsilon=o(T)$ and $T=O(D)$, reaching $\ln N(T)=(2-o(1))T$ in the [weak second moment bound (1)](multiplicative-energy-and-rich-lines-at-every-prime.md#the-maximum-on-each-direction) requires $\ln\Delta=o(D)$. This is an obstruction to proving sharpness just by counting ratios of short binary words.

## The denominator in the power order

Put $`g(y)=\ln|A+yA|-S`$. By [the fiber estimate (6)](multiplicative-energy-and-rich-lines-at-every-prime.md#the-cost-of-a-line), the directions counted have $g(y)\le T+O(\varepsilon)$. Choose $`L=T+C_1 \varepsilon`$ with a sufficiently large absolute $`C_1`$, then choose $C$ sufficiently large in the range of $T$. All the directions thus have the common lift $`\beta=\beta_y`$ of height at most $L$.

We also need the denominator in $O$. For $z\in K^\times$ write

~~~math
                     I_z=\{a\in O:za\in O\}.
~~~

We may replace each direction and its lift by their inverses, with at most a twofold loss in number. There is a list of $\exp(O(\varepsilon))$ nonzero scalars $\lambda\in K$ with $`|N_{K/\mathbb Q}\lambda|\le1`$ such that for each resulting lift, some listed scalar satisfies

~~~math
                            [O:I_{\lambda\beta}]\le e^L.                \tag{2}
~~~

Indeed take the rational relation $W$ in [the proof of (5)–(7)](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md#finding-a-common-marked-factor), with projections $`V_{A_1},V_{A_2}`$, where $`A_i`$ divide a fixed polynomial $G$ of degree $\le k\ll \varepsilon$. Its log absolute minor height is at most $S+T+O(\varepsilon)$ and each projection has height at least $S-O(k)$. Thus on either projection the image of the integer points of $W$ has index at most $e^L$ in the integer points of that projection, by the [image and kernel inequality (2)](heights-under-iteration-of-a-linear-relation.md#heights-of-images-and-kernels).

On the $P$-primary parts the relation is an isomorphism commuting with the shift $U$, restricting on $`V_P`$ to $\beta$. Hence $P$ has equal positive multiplicity $a$ in the two $`A_i`$. Put $`R_i=A_i/P^a`$, $`Q_i=A_i/P`$. Every pair $(v,w)\in W$ satisfies

~~~math
      Q_2(U)w=(\lambda\beta) Q_1(U)v\quad\text{in }V_P,
      \qquad \lambda=R_2(\alpha)/R_1(\alpha).
~~~

Indeed $`Q_i`$ kills the other primary components, and $P(U)^{a-1}$ on the indicated components gives a pair on the graph in $`V_P`$. Interchanging sides if necessary achieves the stated norm bound. The pairs of divisors of $G$ give at most $4^k$ choices.

The integral map $`Q_1(U)`$ sends $`V_{A_1}(\mathbb Z)`$ onto $`V_P(\mathbb Z)`$. In initial-value coordinates the first $d$ outputs can be prescribed in order by monicity of $`Q_1`$. Consequently the subgroup of $`V_P(\mathbb Z)`$ sent into itself by $\lambda\beta$ has index at most $e^L$. This lattice is the integral dual of $O$ with the dual multiplication action. It identifies with $O$ as an $O$-module via the pairing taking the coefficient of $\alpha^{d-1}$ in a product in the power basis. Its matrix is integral with ones on the antidiagonal and zeros before it. This proves (2).

## Counting possible ideals

Write

~~~math
             B=\varepsilon+d\ln(2+L/d)+\sqrt{dL/\ln(2d)}.
~~~

For $0\le v\le L$, both $O$ and the maximal order have at most

~~~math
                            \exp(v+O(B))                              \tag{3}
~~~

integral ideals of index at most $e^v$. For the maximal order use the Euler product at $1+d/(L+d)$, bounded by $\zeta(1+d/(L+d))^d\le(2+L/d)^d$. This also bounds the contribution in $O$ away from rational primes dividing $\Delta$, since the orders coincide locally there by the discriminant-index formula.

There are $O(d)$ rational primes dividing $\Delta$ by the bound on $\ln\Delta$ and the factorial lower bound on the product of distinct primes. Prescribe their index exponents $`a_l`$ at log cost $O(d\ln(2+L/d))$ by stars and bars. The number of ideals of index $l^a$ in $O$ is at most $l^a p(a)$ with $p(a)$ the integer partition number. To see this, pull back to $\mathbb Z[X]$. For an ideal of this index, choose triangular generators $`f_i`$ in degree $i$ with positive leading coefficient $`l^{b_i}`$ and all lower terms reduced by previous generators. The $`b_i`$ are nonincreasing by multiplication by $X$ and sum to $a$, since degrees through $i$ eventually surject onto the finite quotient. Given earlier rows, $`l^{b_{i-1}-b_i} f_i`$ must equal $`Xf_{i-1}`$ modulo those rows. Thus the lower coefficients have at most $`l^{i(b_{i-1}-b_i)}`$ choices by the kernel size of scalar multiplication in a quotient of $\mathbb Z^i$. Multiplying over $i\ge1$ proves the bound.

Since $\ln p(a)\ll\sqrt a$ for $a\ge1$ (evaluate the partition product at $e^{-1/\sqrt a}$ and use $e^x-1\ge x$ in its logarithmic series),

~~~math
  \sum_{l\mid\Delta}\ln p(a_l)
       \ll \sqrt{L\sum_{l\mid\Delta}1/\ln l}
       \ll \sqrt{dL/\ln(2d)}.
~~~

Split the primes at $\sqrt d$ for the last estimate. The primary parts of a finite ring quotient determine its kernel by intersection. Thus for prescribed bad part $`m=\prod_{l\mid\Delta}l^{a_l}`$ we pay $m\exp(O(B))$ choices there and at most $\exp(v+O(B))/m$ on the remaining primes. This gives (3).

## Filling a box by repeated digits

Suppose $N=N(T)>0$. For a lift after orientation put

~~~math
    b(\beta)=\sum_\sigma\ln\max(1,|\sigma\beta|),\qquad
    \ln N\mathfrak b(\beta)=H_K(\beta)-b(\beta)
~~~

where the sum runs over all embeddings and $\mathfrak b$ is the denominator ideal in the maximal order. The number of lifts with $b(\beta)\ge u$ is at most $\exp(2L-u+O(B))$ for $0\le u\le L$. Indeed use (3) for the denominator, of norm at most $e^{L-u}$. For each denominator there are at most $\exp(L+O(B))$ possibilities by [fixed denominator packing](how-many-denominators-can-occur-in-one-binary-sumset.md#returning-to-the-prime). Round the nonnegative log radii up to integers at log cost $O(d\ln(2+L/d))$. In a fixed box the product of distances across embeddings between two distinct points is at least the inverse denominator norm. Dividing by the radii gives maximum-norm separation at least $\exp(-L/d-1)$, proving the packing bound in real dimension $d$.

Thus for $`b_0=2L-\ln N+C_2 B`$ with $`C_2`$ sufficiently large, we have $`b_0\ge B`$ and at least $N/4$ distinct lifts with $`b(\beta)\le b_0`$. Group them by rounded log radii $`\ln R_\sigma`$, scalar $\lambda$ and ideal $`I=I_{\lambda\beta}`$ in (2). By (3) some group has size at least $`\exp(L-O(b_0))`$. We have $`\prod_\sigma R_\sigma\le\exp(b_0+d)`$, and the points lie in the lattice

~~~math
              \Lambda=\lambda^{-1}(O:I),
              \qquad (O:I)=\{z\in K:z I\subseteq O\}.
~~~

The lattice $(O:I)$ is the dual of $I$ in the same coefficient pairing as above. Indeed integrality of that coefficient on $zI$ also tests it on $zIO$, which detects membership in $O$ by unimodularity. Hence $[(O:I):O]=[O:I]$. Also any nonzero $z\in(O:I)$ satisfies $`|N_{K/\mathbb Q}z|\ge1/[O:I]`$ since $zI\subseteq O$. In real coordinates, with one complex plane per conjugate pair, it follows that

~~~math
  \mathop{\mathrm{covol}}(\Lambda)\ge 2^{-d}\sqrt\Delta\,e^{-L},
          \qquad |N_{K/\mathbb Q}v|\ge e^{-L}\quad(0\ne v\in\Lambda).
~~~

Here we used $`|N_{K/\mathbb Q}\lambda|\le1`$.

Take $`q=\lceil 4\exp((L+b_0+d)/d)\rceil`$. The group of lifts just selected has **distinct residues modulo $q\Lambda$**, since a difference has absolute norm at most $`2^d\prod_\sigma R_\sigma<q^d e^{-L}`$. Therefore the sums of $r$ independently chosen elements from this group with coefficients $1,q,\ldots,q^{r-1}$ are all distinct, by successive reduction and division. There are at least $`\exp(rL-O(rb_0))`$ such sums.

Put $r=1+\lceil D/L\rceil$, so $q^{r-1}\ge d$. Enlarge the radii once to $`R'_\sigma=R_\sigma\max(1,|\sigma\alpha|)^d`$. Their product increases by $`\exp(dH_K(\alpha))\le e^d`$. This enlarged box contains $d$ independent lattice vectors, obtained by multiplying any one selected lift by the first $d$ powers of $\alpha$. This uses $O\Lambda\subseteq\Lambda$. It follows by rounding in that basis that a fundamental region of $\Lambda$ fits in the box with radii $`dR'_\sigma`$. Indeed the rounding gives a region for a sublattice and one can retain one representative per lattice coset inside it.

The digit sums have coordinates of size at most $`2q^{r-1}R_\sigma`$. Their translates of this fundamental region fit inside the box with radii $`3q^{r-1}R'_\sigma`$. Comparing volumes gives

~~~math
  rL-O(rb_0)+\tfrac12\ln\Delta-L-O(d)
     \le (r-1)d\ln q+b_0+O(d)\le (r-1)L+O(rb_0).
~~~

Consequently $`\ln\Delta\ll (1+D/L)b_0`$. Substituting the definition of $`b_0`$, using $L\ge T$ and absorbing the change from $L$ to $T$ in $B$ proves (1).
