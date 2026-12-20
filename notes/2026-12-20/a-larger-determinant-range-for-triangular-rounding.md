# A larger determinant range for triangular rounding

The [backward rounding argument](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md) can handle the square of a contraction from its original determinant range. We improve the overlap estimate in the rearrangement step and use a piecewise linear auxiliary function. The numerical inequality below has an integer certificate.

**Theorem.** Put

~~~math
                \Lambda=\frac{211}{5000}-\frac1{128^2}
                          >\frac{97}{2304}
                          =\left(\frac{49}{48}\right)^2-1 .
~~~

Let $A$ be a real lower triangular $N$ by $N$ matrix with diagonal one and $\sum_{j>i} A_{ji}^2\le\Lambda$ in every column. For every $v\in[-1/500,1/500]^N$ there are signs $s_i$ with

~~~math
                    \|A^{-1}(s-v)\|_\infty\le 300 .                    \tag{1}
~~~

Consequently if $T$ is a real square matrix of spectral radius less than one and $|\det T|\ge(1+\Lambda)^{-1/2}$, then for every vector $b$,

~~~math
 \left\{\sum_{i\ge0}v_i T^i b: |v_i|\le 1/500\right\}
       \subseteq
 \left\{\sum_{i\ge0}s_i T^i b: s_i\in\{-1,1\}\right\}.                \tag{2}
~~~

In particular $|\det T|\ge48/49$ suffices. The left side has interior about zero when $b$ is cyclic.

For a nontorsion algebraic unit with a neutral conjugate, the [exact central box](#the-exact-central-box) at each compatible count now holds up to log Mahler measure $\tfrac12\ln(49/48)$. For hyperbolic units the two successive parity separations in the existing argument give that box up to $\tfrac14\ln(49/48)$.

## A bound on total variation under translation

Let $f\ge0$ be a real Sobolev function on Euclidean space with $`\|f\|_2=1`$ and $`\|\partial_e f\|_2\le1`$ for a vector $e$. Put $p=f^2$. For $0\le h\le1$ we claim

~~~math
 \begin{aligned}
 D&=\tfrac12\int |p(x)-p(x-he)|\,dx
  \\ &\le h\sqrt{1+h^2/9}-h^2/3
   \le h-h^2/3+h^3/18 =: B(h).
 \end{aligned}                                                       \tag{3}
~~~

Suppose $h>0$ and $e\ne0$. Choose a real function $|w|\le1$ attaining the absolute value in the integral by multiplication with the difference. Set

~~~math
        F(x)=-\frac1h\int_0^h w(x+te)\,dt,\qquad
        u=\int (1-F^2)p,\qquad d=D/h .
~~~

Then $|F|\le1$, $\partial_e F=(w(x)-w(x+he))/h$ and $|\partial_e F|\le2/h$. Integration by parts gives

~~~math
         d=\tfrac12\int(\partial_e F)p
           =-\int F f\partial_e f\le\sqrt{1-u}.
~~~

We may integrate along lines since $p$ and its first derivatives are integrable and $F$ has bounded derivative there. Splitting off the derivative of $F-F^3/3$ gives a second bound,

~~~math
 d=\tfrac12\int (1-F^2)(\partial_e F)p-\tfrac13\int F^3 f\partial_e f
             \le u/h+\sqrt{1-u}/3 .
~~~

Write $t=\sqrt{1-u}$ and $t_0=\sqrt{1+h^2/9}-h/3$. For $t\le t_0$ the first bound suffices. For $t\ge t_0$ the second bound $(1-t^2)/h+t/3$ decreases with $t$ since $t_0>h/6$, and equals $t_0$ at $t_0$. This proves (3) by $\sqrt{1+x}\le1+x/2$. The excluded cases give zero directly.

## The height estimate

Use the even continuous function $G$ supported on $[-3,3]$, linear between the nodes $3i/16$ for $0\le i\le16$ on the positive half. Its first twelve heights are all $8000$, followed by $7520,6520,4912,2664,0$. Put

~~~math
 U=\int G^2=323859136,\qquad g=G/\sqrt U,\qquad
 E=\int (g')^2=\frac{7983232}{15180897}.
~~~

Take $f$ as above with norm one, now with a vector $v$ satisfying

~~~math
         \|\partial_v f\|_2^2\le \frac{211}{5000}E
                      <\left(\frac{149}{1000}\right)^2 .
~~~

For $F(y,s)=f(y+sv)g(s)$ let $`F^*`$ be the symmetric decreasing rearrangement in $s$ at each $y$. Its mean absolute height satisfies

~~~math
 \begin{aligned}
 M&=\iint |s| F^*(y,s)^2\,dy\,ds
  \\ &=\frac1{4U}\iint\!\int
      \min\{G(s)^2 f(y+sv)^2,G(r)^2 f(y+rv)^2\}\,dy\,ds\,dr
     >1+\frac1{1000}.
 \end{aligned} \tag{4}
~~~

The equality follows by integrating over levels of the squared function. A centered interval of length $l$ has absolute first moment $l^2/4$.

To prove the inequality let $a=G(s)^2$, $b=G(r)^2$, $f_s(y)=f(y+sv)$ and $h=149|s-r|/1000$ for $s,r\in[-3,3]$. Twice the inner integral in (4) equals $a+b-L$, where

~~~math
 \begin{aligned}
 L&=\int|a f_s^2-b f_r^2|
  \\ &\le\min\left\{\sqrt{(a-b)^2+4ab h^2},
                      \ |a-b|+2\min(a,b)B(h)\right\}.
 \end{aligned} \tag{5}
~~~

For the first bound, factor the difference of squares and apply Cauchy–Schwarz. The result squared is at most $(a+b)^2-4ab\langle f_s,f_r\rangle^2$, and $`1-\langle f_s,f_r\rangle^2\le\|f_s-f_r\|_2^2\le h^2`$. For the second bound, separate the excess of the larger weight and apply (3) to the common weight with $e=1000v/149$. Here $h<1$.

### Integer certificate for (4)

Use simultaneous reflection and the interchange of $s,r$. On the positive half divide each of $s$ and $t=|r|$ into $32$ cells of length $3/32$, indexed from zero. For cell indices $i\le j$ sum both choices of $|s-r|=|t\pm s|$. The cell average of $L$ is at most the square root of the cell average of the radicand in (5). When $i<j$ it is also bounded by the cell average of the second expression since $a\ge b$ and the sign of $t\pm s$ is fixed. All quantities to be averaged are polynomials of degree at most five in each variable separately. In particular the square root is taken **after** averaging its radicand.

Use the five equally spaced nodes including both endpoints, with weights $(7,32,12,32,7)/90$. This integrates powers of degrees zero through five exactly, as is checked on the unit interval. The code uses raw weights in both variables. With $h$ stored as a numerator over $H_0=128000$, the quantities $X,Y,Z$ are $90^2$ times the averages of $a+b$, the radicand times $H_0^2$, and the second bound times $9H_0^3$ for $i<j$. Thus each integer `loss` bounds $90^2$ times the average loss from above. The diagonal cells are taken in full, once per sign.

~~~python
from fractions import Fraction as F
from math import isqrt

G = [8000]*12 + [7520, 6520, 4912, 2664, 0]
U = sum(F(a*a + a*b + b*b, 8) for a, b in zip(G, G[1:]))
E = F(32, 3)*sum((a-b)**2 for a, b in zip(G, G[1:]))/U
assert U == 323859136 and E == F(7983232, 15180897)
assert E*F(211, 5000) < F(149, 1000)**2

def sq(u):
    i, j = divmod(u, 8)
    if i == 16:
        return 0
    return (G[i] + j*((G[i+1]-G[i])//8))**2

W = [7, 32, 12, 32, 7]
H0 = 128000
S = 0
for i in range(32):
    for j in range(i, 32):
        for sign in [1, -1]:
            X = Y = Z = 0
            for k, w in enumerate(W):
                for l, v in enumerate(W):
                    s = 4*i + k
                    r = 4*j + l
                    a = sq(s)
                    b = sq(r)
                    h = 447*abs(r + sign*s)
                    X += w*v*(a+b)
                    Y += w*v*((a-b)**2*H0**2 + 4*a*b*h**2)
                    if i < j:
                        Z += w*v*((a-b)*9*H0**3 +
                                  b*(18*h*H0**2 - 6*h**2*H0 + h**3))
            loss = isqrt(8100*Y)//H0 + 1
            if i < j:
                loss = min(loss, Z//(9*H0**3) + 1)
            S += (X-loss)*(1 if i == j else 2)

assert S == 1195836369394566
lower = F(3, 32)**2*S/(4*8100*U)
assert lower == F(199306061565761, 198979053158400)
assert lower > F(1001, 1000)
~~~

Indeed $M$ is $1/(8U)$ times the integral of $a+b-L$ on $[-3,3]^2$. Simultaneous reflection gives the extra factor two in the final lower bound. This proves (4).

## Backward rounding

Recall the [energy and section argument](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#energy-matrices-on-convex-sets). A bounded open convex set $K$ admits $P>0$ if some nonnegative unit $f\in H^1_0(K)$ satisfies $\int\nabla f\nabla f^{\mathsf T}\preceq P^{-1}$. If $v^{\mathsf T}P^{-1}v\le(211/5000)E$, use the sections

~~~math
   J_y=\{s\in(-3,3):y+sv\in K\},\qquad K_t=\{y:|J_y|>2t\}.
~~~

The set $K'=K_{1+1/1000}$ admits $P'=P+E^{-1}vv^{\mathsf T}$. To see this, rearrange the lift of the zero extension of $f$ as in (4). By contraction of rearrangement under horizontal displacement with arbitrary simultaneous vertical displacement, the integrated horizontal energy in direction $u$ is at most

~~~math
  \inf_{a\in\mathbb R}\big((u+av)^{\mathsf T}P^{-1}(u+av)+Ea^2\big)
                         =u^{\mathsf T}(P')^{-1}u .
~~~

The normalized horizontal slices are admissible Dirichlet tests on $K_{|s|}$ for almost every height of positive mass. As in the [section selection argument](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#selecting-the-section), the first Dirichlet energy for any positive definite quadratic form is increasing and convex in $t$ on the nonempty sections. Jensen at the mean height $M$ and (4) give the required matrix bound on the nonempty set $K'$. For $|u|\le1/500$ translating by $uv$ loses at most $1/500$ of the clipped interval length, so the new interval still has length greater than two and contains $1$ or $-1$. Hence

~~~math
          K'+[-1/500,1/500]v\subseteq (K+v)\cup(K-v).
~~~

Start with $K_N=A(-300,300)^N$ and use the matrices

~~~math
       P_i=E^{-1}\left(128^2AA^{\mathsf T}
                           +\sum_{j>i} e_j e_j^{\mathsf T}\right).
~~~

The product cosine test on the cube gives admission of $P_N$ after transport by $A$ since $(\pi/600)^2<E/128^2$. At step $i$ express $e_i=Ae_i-\sum_{j>i}A_{ji}e_j$ in the columns of $128 A$ and the already processed basis vectors. The minimum squared coefficient norm in this list is $e_i^{\mathsf T}P_i^{-1}e_i/E$, so

~~~math
      e_i^{\mathsf T}P_i^{-1}e_i
          \le E(128^{-2}+\Lambda)=\frac{211}{5000}E .
~~~

The section construction with $v=e_i$ gives $K_{i-1}$ admitting $P_{i-1}$ and preserves central symmetry. Thus $0\in K_0$ and the successive inclusions give (1).

For (2) take the [triangular Toeplitz construction](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#from-a-finite-matrix-to-an-infinite-expansion) with symbol $\prod_\lambda(1-z/\lambda)/(1-\bar\lambda z)$ over the eigenvalues of $T$ with multiplicity. Parseval gives squared tail $|\det T|^{-2}-1\le\Lambda$. The symbol vanishes at $T$ by Cayley–Hamilton, so the same diagonal limit of (1) proves (2).

## The exact central box

Let $\beta$ be a nontorsion algebraic unit, $H=\ln M(\beta)$ and $`H_*=\ln(49/48)`$. Write $O=\mathbb Z[\beta]$ and $h_n=\tfrac12\sum_{i=0}^{n-1}\beta^i$. Suppose either

* $\beta$ has a unit-circle conjugate and $`H\le H_*/2`$, or
* $\beta$ is hyperbolic and $`H\le H_*/4`$.

Then for some $c>0$, all sufficiently large $n$, and every integer $|k-n/2|\le cn$, every $z\in k+(\beta-1)O$ satisfying

~~~math
 |\sigma(z-h_n)|\le c\begin{cases}
        |\sigma\beta|^n & |\sigma\beta|>1,
        \\ n & |\sigma\beta|=1,
        \\ 1 & |\sigma\beta|<1
 \end{cases}                                                        \tag{6}
~~~

at all embeddings is a sum of exactly $k$ distinct powers among $1,\beta,\ldots,\beta^{n-1}$. The constants may depend on the unit. With the count unrestricted, every $z\in O$ satisfying (6) is attained, since one can choose $k$ near $n/2$ in the required class modulo the absolute value of the minimal polynomial at one.

Here are the changes to the two proofs. In the [bounded approximation for a unit](../2026-12-19/every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md#a-bounded-approximation-at-all-embeddings), take the unit to be $\gamma$. The symbol including both the neutral factors and the count has squared tail at most

~~~math
         e^{2\ln M(\gamma)}(2/(1+r))^{2(s_\gamma+1)}-1 ,
~~~

where $s_\gamma$ counts neutral conjugates. If $`\ln M(\gamma)\le H_*`$, its limit bound as $r\uparrow1$ is at most $97/2304<\Lambda$. Fix $r<1$ close enough to apply (1). In the interpolation argument allocate $1/1000$ to the expanding targets and $1/1000$ to the neutral targets and count. The error bound $300$ still gives a fixed absolute error in the embedding space. This also proves the [hyperbolic bounded approximation](thickness-and-full-density-for-hyperbolic-units.md#approximation-in-a-growing-box) with $s_\gamma=0$.

For a neutral conjugate, the [correction argument](../2026-12-19/every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md#every-integer-correction-can-be-made-outside-a-prescribed-interval) only uses that approximation at $\gamma=\beta^2$, with $`\ln M(\gamma)\le2H\le H_*`$. The packing, placement of all corrections on odd sites and adjustment of the even sites therefore give (6) when the fields agree. The [degree induction](../2026-12-19/every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md#when-squaring-identifies-conjugates) applies unchanged when the degree drops, since then $\ln M(\gamma)=H$.

For a hyperbolic unit, [Bohr density](thickness-and-full-density-for-hyperbolic-units.md#bohr-density-from-the-torus) for a single list also holds up to $`H_*`$ by (2), since both contractions have determinant of modulus at least $48/49$. Thus the [thickness theorem](thickness-and-full-density-for-hyperbolic-units.md#thickness-by-separating-the-two-parities) for the two-sided binary sums with count holds for $`H\le H_*/2`$. Applying thickness on the odd sites of the [exact reading argument](thickness-and-full-density-for-hyperbolic-units.md#from-one-finite-set-of-corrections-to-exact-readings) requires $`2H\le H_*/2`$, giving the stated $`H_*/4`$. At a degree drop both inductions preserve the log measure. In particular this application gives no hyperbolic exact box throughout the larger thickness range.

## Hyperbolic overlaps without an exact central box

For hyperbolic units a finite automaton removes both parity losses for the overlap estimates. Let $\beta$ be hyperbolic, $H=\ln M(\beta)$ and $r=e^{-H}$. Write $A_n$ for the binary sums on the first $n$ powers starting with one, $s_n=|A_n|$, $`A_0=\{0\}`$. In the real space of expanding embeddings let $T$ multiply by the reciprocal of $\beta$ coordinatewise, $e$ be the vector of ones and

~~~math
           E_+=\left\{\sum_{i\ge0}\epsilon_i T^i e:
                                \epsilon_i\in\{0,1\}\right\}.
~~~

We assume only that $E_+$ has interior. By (2) and Vandermonde cyclicity, **$`H\le\ln(49/48)`$ suffices**. Indeed $|\det T|=r$ and changing signs to bits gives a translated, rescaled copy of the signed attractor.

There are constants $q,c>0$ depending on the unit such that $r^n s_n=q+O_\beta(e^{-cn})$. Moreover each of the following three quantities is $r^m(1+O_\beta(e^{-c(n-m)}))$ uniformly in $0\le m\le n$,

~~~math
      \frac{s_{n-m}}{s_n},\qquad
      \max_z\frac{|A_n\cap(z+\beta^m A_n)|}{s_n},\qquad
      \frac1{s_n}\#\{a\in A_n:\beta^m a+w\in A_n
                                      \text{ for some }w\in A_m\}.     \tag{7}
~~~

The same applies to the untranslated intersection, by the common lower bound $s_{n-m}/s_n$. The last expression allows a different continuation for each starting sum, as in the [block replacement argument](pointwise-binary-overlaps-by-replacing-the-last-block.md).

### A periodic limit for the prefix counts

Read words from high to low, allowing leading zeros. For each fixed length keep the lexicographically first word for each value. These words form a regular language. In fact equality of two words of equal length is recognized by following the difference $u$ of their prefix values, starting and ending at zero, with transition $u\mapsto\beta u+i-j$ for the next bits $i,j$. For any pair ending in equality, $u$ is bounded at each contracting embedding by geometric summation from the start. At each expanding embedding solve backwards from the end to obtain a geometric bound as well. These bounds restrict $u$ to a finite subset of the order lattice, so we can discard a path leaving it. Guessing a lexicographically earlier word and testing equality recognizes the noncanonical words. Determinizing and complementing yields the claim. Every prefix of a canonical word is canonical, since replacing a prefix by an earlier one of the same value preserves the full value.

Use a deterministic automaton with the dead states removed. Every remaining reachable state accepts the empty suffix by the prefix property. Let $C_i(l)$ count the accepted suffixes of length $l$ starting at state $i$. We have

~~~math
        1\le r^n s_n\ll_\beta1,\qquad r^l C_i(l)\ll_\beta1.
~~~

Indeed the $s_n$ images of $T^n E_+$ by the distinct prefix translations cover $E_+$, giving the first lower bound by volume. The upper bound is lattice packing since the contracting coordinates are bounded and the expanding radii are $O_\beta(|\sigma\beta|^n)$. For each state prepend a fixed prefix reaching it to get the suffix bound.

Write $B$ for the nonnegative transition count matrix of this automaton. The row sums of $(rB)^l$ are $r^l C_i(l)$, hence its powers are bounded. All eigenvalues of modulus one are semisimple and are roots of unity by Perron–Frobenius on the irreducible diagonal blocks. Thus there is a period $D$ and an $\eta>0$ such that for every state

~~~math
           r^l C_i(l)=c_i(l\bmod D)+O_\beta(e^{-\eta l}).              \tag{8}
~~~

The constants are uniform in the state since there are finitely many.

### Identifying the periodic limits

On $E_+$ use the endpoint measures

~~~math
        \mu_n=r^n\sum_{a\in A_n}\delta_{\beta_+^{1-n}a_+}.
~~~

For every fixed prefix of length $k$ ending at state $i$, the mass assigned to words with that prefix is $r^k r^{n-k} C_i(n-k)$. By (8) it converges on each residue class of $n$ modulo $D$. The endpoints in such a prefix lie in a translate of $T^k E_+$ of diameter tending to zero as $k\to\infty$. Approximating continuous tests by their values at one point per prefix shows that $\mu_n$ has a weak limit on each residue class.

All these limits are the same multiple of Lebesgue measure restricted to $E_+$. Indeed apply the [stationary endpoint law (7)](ordinary-overlaps-averaged-over-width.md#why-equality-forces-each-sample-to-be-constant) to widths $1$ through $N$ as $N$ tends to infinity. Its proof applies under the present interior assumption. The mass bounds were proved above, the two endpoint inclusions by appending a bit hold as written there, and the bound on densities of weak limits uses just the scaled order lattice. Explicitly, scale the expanding coordinates by $\beta_+^{1-n}$ while leaving the contracting coordinates fixed. The covolume is comparable to $r^n$ and the shortest nonzero vector has length $\gg_\beta r^{n/\deg\beta}$ by the integer norm of a difference. The successive minima bound then gives covering radius $O_\beta(r^{n/\deg\beta})$, so cell counting against continuous tests gives bounded densities after projection from the bounded contracting box. These are exactly the inputs of the stationary argument.

The resulting law of sequences of measures is uniform over the $D$ phases of the periodic limits, counted with repetition. Almost every such sequence is constant in time and spatially uniform by that law. Thus every phase has the same limit $`q\,\mathbf1_{E_+}\,dx/|E_+|`$ with $q>0$. Applying (8) at the starting state gives the asserted exponential convergence of $r^n s_n$ and the first estimate in (7).

### An exponential estimate for the outer neighborhood

Fix a closed ball $D_0$ about zero large enough to contain $E_+-E_+-E_+$ and $E_+-E_+$, in a norm with $`\|T\|<1`$. Write $N_j=\partial E_++T^j D_0$. Choose a positive-volume ball $W$ with closure in the interior of $E_+$, and a fixed integer $J$ large enough that $W+T^J D_0$ lies inside that interior. Given $x\in N_j$, write $x=y+T^j d$ with $y\in\partial E_+$ and $d\in D_0$. Use a prefix of length $j$ for $y$, so $y=p+T^j u$ with $u\in E_+$.

Then $p+T^j W$ lies in $N_j$ since $W-u\subset D_0$, and misses $N_{j+J}$ since adding $T^{j+J}D_0$ stays inside the interior of $E_+$. From $x$ this patch is reached by shifts $T^j v$ with $v\in W-u-d\subset D_0-D_0$. Consequently

~~~math
 |W||N_j|
 \le\int_{D_0-D_0}\int_{N_j}
                \mathbf1_{N_j\setminus N_{j+J}}(x+T^j v)\,dx\,dv
 \le |D_0-D_0|\,|N_j\setminus N_{j+J}|.
~~~

Since the neighborhoods are nested, this gives $|N_j|=O_\beta(e^{-\eta' j})$ for some $\eta'>0$. Every point of $(E_++T^j D_0)\setminus E_+$ lies in $N_j$ by following the segment to a point of $E_+$. In particular

~~~math
             |E_++T^j D_0|\le |E_+|+O_\beta(e^{-\eta' j}).            \tag{9}
~~~

### Counting the relevant prefixes

Fix $m\le n$ and take $k=m+\lfloor(n-m)/2\rfloor$. For the translated overlap the endpoint $\beta_+^{1-n}a_+$ of any qualifying $a\in A_n$ lies in a translate of $T^m E_+$, by writing $z+\beta^m a\in A_n$. For the last quantity in (7) it lies in $T^m E_+-T^n E_+$ since $\beta_+^{1-m}w_+\in E_+$, also for the empty continuation. In either case it suffices to count endpoints in

~~~math
                      x+T^m E_+-T^n E_+
~~~

with a uniform bound in $x$.

Select the canonical prefixes of length $k$ whose cylinders meet this set. The number selected is $O_\beta(r^{-(k-m)})$. In fact each prefix gives a distinct order point, with bounded contracting coordinates. Its normalized expanding coordinate is the translation of its cylinder and lies in

~~~math
                  x+T^m E_+-T^n E_+-T^k E_+ .
~~~

Undoing the normalization multiplies by $\beta_+^{k-1}$. This gives a translated box of expanding radii $O_\beta(|\sigma\beta|^{k-m})$. Lattice packing gives the claimed count, independent of $x$.

For this fixed selection, let the word length tend to infinity through the residue class of $n$ modulo $D$, holding $n,k,m,x$ fixed in the selection rule. By (8) the mass of the selected prefixes at length $n$ differs from its limiting mass by at most

~~~math
           O_\beta(r^{-(k-m)}r^k e^{-\eta(n-k)})
                            =O_\beta(r^m e^{-\eta(n-k)}).
~~~

The union of their cylinders is closed. It lies in

~~~math
       x+T^m E_+-T^n E_++T^k(E_+-E_+)
              \subseteq x+T^m(E_++T^{k-m}D_0),
~~~

since $T^l E_+\subseteq E_+$ for every $l\ge0$ by prepending zero bits. The closed-set bound for the weak limit and (9) therefore bound the limiting mass by $q r^m(1+O_\beta(e^{-\eta'(k-m)}))$. Divide by $r^n s_n$ and use the common lower bound $s_{n-m}/s_n$. This proves (7) with a possibly smaller positive $c$.
