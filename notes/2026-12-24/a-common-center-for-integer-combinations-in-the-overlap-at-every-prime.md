# A common center for integer combinations in the overlap at every prime

## The finite statement

At an odd prime $p$ take $`n=\lceil\log_2 p\rceil`$ and a multiplier $x$ of order at least $n$. Write

~~~math
 \begin{gathered}
 A_j=\sum_{i=0}^{j-1}\{0,x^i\},\qquad S_j=\ln|A_j|,\qquad
 A=A_n,\qquad S=S_n,\qquad s=S/n,\qquad L=\ln(1/s),
 \\ D=(A-A)\cap x^{-n}(A-A),\qquad b=\ln|D|,\qquad
 Q=2S-S_{2n}.
 \end{gathered}
~~~

Here the sum of sets uses independent choices. For a set $B$ in the prime cycle put

~~~math
 \mathcal P_{h,R}(B)=
 \left\{\sum_{y\in B}\sum_{i=0}^h a_{y,i}x^i y:
         a_{y,i}\in\mathbb Z,\quad\sum_{y,i}|a_{y,i}|\le R\right\}.
~~~

Thus the choices can mix different directions, different shifts and both signs.

**Theorem.** Uniformly for all sufficiently small $s$, we have $Q\gg L$ and $b=Q+O(Q/L)$. There is one $z\in A$ such that for every pair of integers $0\le h\le n/2$, $R\ge1$, there is a set $B$ with

~~~math
 \boxed{\begin{aligned}
     \ln |B|&\ge b-2hs-O\left(\frac{b\ln(2R)+hs}{L}\right),
     \\ z+\mathcal P_{h,R}(B-B)&\subseteq A,
     \\ z+x^n\mathcal P_{h,R}(B-B)&\subseteq A .
 \end{aligned}}                                                       \tag{1}
~~~

One may take $0\in B$, so $B\subseteq D$. Also there is a set $W\subseteq A$ with

~~~math
 \begin{aligned}
      \ln |W|&\ge S-hs-O\left(\frac{b\ln(2R)+hs}{L}\right),
      \\ z+\mathcal P_{h,R}(W-W)&\subseteq A .
 \end{aligned}                                                       \tag{2}
~~~

In particular, given $`0<\epsilon<1`$, some $`c_\epsilon>0`$ allows

~~~math
       h=\lfloor c_\epsilon b/s\rfloor,\qquad
       R=\lfloor s^{-c_\epsilon}\rfloor,\qquad
       |B|\ge |D|^{1-\epsilon}.                                      \tag{3}
~~~

These conclusions require neither minimization nor a prescribed rate of decay. The [earlier orbit bound](../2026-12-23/a-common-orbit-in-the-two-block-overlap-at-every-prime.md#no-assumed-speed-of-decay) counts elements surviving consecutive shifts. The new assertion places entire sums of those shifts inside two translates with one common center. It applies at every slow input. The [construction on selected bands](many-disjoint-binary-sets-retaining-the-two-block-loss.md#a-common-set-of-directions-at-the-original-prime) gives longer integer progressions for its minimizing inputs.

## Bounds at the original prime

For a width $v$ let $`\Lambda_v`$ be the integer kernel of evaluation at $x$ modulo $p$. Write

~~~math
      B_t(v)=\min_{M\subseteq\Lambda_v}
                   \{\ln\det M+t(v-\mathop{\mathrm{rank}} M)\},
        \qquad u=\ln\sqrt2 ,
~~~

with determinants taken in the spans. Use the greatest-rank minimizer $`M_t(v)`$, with codimension $`k_t(v)`$. Let $F$ be the primitive positive-leading polynomial gcd of the rows at $u,n$. Put $H=\ln M(F)$ for its log Mahler measure and $X=S-nH$.

The [estimates for the actual gcd](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#passing-to-support-for-the-actual-gcd) and [two-block comparison at a prime](../2026-12-23/a-common-orbit-in-the-two-block-overlap-at-every-prime.md#two-overlapping-representations) give

~~~math
      0\le H\le s,\qquad L\ll X\le S,\qquad X\ll Q,\qquad
      B_u(v)\le vH+O(X)\quad(1\le v\le n).                           \tag{4}
~~~

For the last assertion $`B_u(n)-nH\asymp X`$ and $`B_u(v)-vH`$ is nondecreasing. Indeed padding into width $n$ puts all the rows of $`M_u(v)`$ among multiples of $F$. Intersecting with the last-coordinate hyperplane costs a rank-one quotient of length at least $e^H$ if the coordinate is active. This follows by Jensen and Parseval on the residual polynomial, which is still a multiple of the monic $F$ with nonzero integral leading coefficient. Otherwise shortening saves the price $u$.

We use two consequences of the [concave weighted cost, (3)](the-affine-and-digit-counts-at-every-slow-multiplier.md#the-volume-estimates-used-below), in which $jA$ denotes addition of $j$ copies. They are

~~~math
          \ln |3A|\le S+O(X/L),\qquad
          S_{n-h}\ge S-hs-O((X+hs)/L)\quad(0\le h\le n/2).           \tag{5}
~~~

For the first, raising the price by $\ln 3$ increases the cost by at most $`k_u(n)\ln3\ll X/L`$, as the greatest-rank weighted optimizer contains the ordinary one. For the second, the cost at width $n-h$ is at least $(1-h/n)$ times that at $n$ by concavity from zero. The errors in the two comparisons with the support are $O((X+hs)/L)$, since the gcd at the shorter width is divisible by $F$.

For clarity, $Q\le b$ follows from the largest fiber of $(a,c)\mapsto a+x^n c$ on $A^2$, by fixing a reference pair and taking differences of the second entries. Conversely choose one decomposition $`w=a_w+x^n c_w`$ for each attained total. The map

~~~math
            (w,y)\longmapsto (a_w-x^n y,c_w+y)\quad (y\in D)
~~~

is injective into $(A+A-A)^2$. The sum recovers $w$ and hence the chosen decomposition. Since $-A$ is a translate of $A$, (5) gives $b\le Q+O(X/L)$.

## A small integral neighborhood inside the binary sums

We construct a monic polynomial $G$ with $G(0)=\pm1$, $G(x)=0\bmod p$ and

~~~math
                         1\le d=\deg G\ll X/L .                       \tag{6}
~~~

In power-basis coordinates in $\mathbb Z[T]/(G)$ write $`v_i`$ for the column of $T^i$, $`V=(v_0,\ldots,v_{n-1})`$ and $Z=V[-1/2,1/2]^n$. We will have an integral $`z_0`$ such that

~~~math
       \boxed{\displaystyle
        z_0+\big(\mathbb Z^d\cap \tfrac1{50} Z\big)
                         \subseteq V\{0,1\}^n.}                       \tag{7}
~~~

The extra polynomial factors need not be removed. We retain them to round in the full lattice, and reduce at $x$ only after rounding.

Put $m=\lceil Xs^{-1/2}\rceil$ and $\lambda=s^{1/4}$. Then $m/n\ll\sqrt s$ by (4). For $m\le v\le2m$,

~~~math
     B_\lambda(v)\le B_u(v)\ll X,\qquad
          1\le k_\lambda(v)\ll X/\lambda=o(m).
~~~

Here nonzero integral lattice determinants are at least one, and a full rank trial has determinant at least $p$ with $\ln p\gg n\gg X$. The [nesting and consecutive-width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) shows that the codimensions decrease weakly and that at some $`m\le j<2m`$ two successive values agree, say at $d$. At that width $`M_\lambda(j)`$ is the full lattice $`T_j`$ of fitting shifts of a primitive degree-$`d`$ polynomial $G$ with nonzero endpoints vanishing at $x$ modulo $p$. Indeed the saturation index in the ambient integer lattice divides $p$ and is at most $`e^{O(X)}<p`$.

The log determinant is at least $(j-d)\ln M(G)$ by orthogonalizing the shifts in order and using Jensen, so $\ln M(G)\ll\sqrt s$. Both endpoint coefficients must therefore be units. Normalize the leading coefficient to one. The [disjoint block bound (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) gives

~~~math
          \tfrac d2\ln\lfloor j/d\rfloor\le\ln\det T_j\ll X.
~~~

Since $j/d\gg s^{-1/4}$ this proves (6).

Let $`T_i`$ denote the lattice of fitting multiples of this same $G$ at any width $i\ge j$. Every rank-$`a`$ sublattice of $`T_j^\vee`$ has covolume at least $e^{-\lambda a}$ by optimality at $\lambda$. Indeed after saturation it is dual to an orthogonal quotient, whose covolume is at most $e^{\lambda a}$ by comparison with its kernel. Also $`T_{j+1}=M_\lambda(j+1)`$ by the two padded copies and the rank equality for codimensions. Hence

~~~math
                 \ln(\det T_{i+1}/\det T_i)\le\lambda\quad(i\ge j).
~~~

At $j$ use the trial obtained by padding $`T_j`$ without a rank increase. Later increments cannot increase since shifting the preceding orthogonalization trial is allowed. Thus the [oblique cube theorem (2)–(3)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#a-covering-estimate) applies at width $n$, since $j/n\to0$. Every vector of the real kernel of $V$ is within $1.47$ in sup norm of an element of $`T_n`$.

Each column of $V$ has ordinary leverage at most $2\lambda$ since it is an endpoint of a $(j+1)$-block and the determinant ratio above bounds its inclusive leverage by $1-e^{-2\lambda}$. Use the [integer center argument (7)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits) to put the center $V\mathbf1/2$ within $V[-0.015,0.015]^n$ of an integer $`z_0`$. Any target on the left of (7) then has a real preimage within $0.025$ of the constant half and an integral preimage by the first $d$ columns. Correct their difference by the covering estimate. The new integral preimage is within $`1.47+0.025<1.5`$ of the constant half, hence binary.

## Packing two representatives at once

Reduce $`z_0`$ at $x$ to get $z$. Put $v=n-h$ and $`Z_v=\sum_{0\le i<v}[-1/2,1/2]v_i`$. Multiplication by $T^j$ in the quotient sends $`Z_v`$ into $Z$ for each $0\le j\le h$. Cover $`Z_v`$ by at most $(1+200R)^d$ translates of $`Z_v/(100R)`$. For instance take a maximal collection of disjoint interiors of translates of $`Z_v/(200R)`$ centered in $`Z_v`$ and double their radii. Two points assigned to the same translate differ by a vector in $`Z_v/(50R)`$.

For every residue in $`A_v`$ choose a binary representative and lift it to its integer power-basis column modulo $G$. After subtracting the common half-sum of these $v$ columns the lifts lie in $`Z_v`$. Assign each residue the index of a covering translate. A largest class $W$ satisfies $`\ln|W|\ge S_v-d\ln(1+200R)`$. Any integer combination in (2) lifts using differences of these representatives to an integer in $Z/50$ by convexity and symmetry. Apply (7) and reduce. This proves (2) by (4)–(6).

For (1) take a largest fiber of $(a,c)\mapsto a+x^n c$ on $`A_v^2`$. Its size is at least $`\exp(2S_v-S_{2n})`$. Keep a largest class after recording **both** covering indices. Take the second entries, translated by one of them to include zero, as $B$. They are distinct and

~~~math
           \ln |B|\ge 2S_v-S_{2n}-2d\ln(1+200R).
~~~

To lift a difference in $B-B$ take the difference of second representatives. To lift its multiple by $x^n$ take the negative difference of first representatives. Both lie in $`Z_v/(50R)`$. The defining equality of the fiber is needed only in the prime field. Apply the same convexity argument to both lifts and use (7). This proves the two inclusions with exactly the same center. Equations (4)–(6) give the asserted size. Finally $b\le 2S$, so choosing $`c_\epsilon`$ sufficiently small in (3) ensures $h\le n/2$ and the claimed count.

In particular, a sufficient condition for a uniform positive growth rate would be an absolute upper bound on $h/b$ when $`|B|\ge |D|^{0.99}`$, $b>0$, $R\ge h/b$ and both inclusions of (1) hold. Indeed in (1) take $h=\lfloor b\exp(\sqrt L)\rfloor$ and $R=\lceil\exp(\sqrt L)\rceil$. Proving such a bound remains open.
