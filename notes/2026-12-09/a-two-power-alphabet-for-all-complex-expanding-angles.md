# A two-power alphabet for all complex expanding angles

Let $\alpha=re^{i\theta}$ be an algebraic unit whose only conjugates of modulus greater than one are $\alpha,\bar\alpha$, with $\alpha$ nonreal. Put $\ell=\ln r$, $H=2\ell=\ln M(\alpha)$ and $L=\ln(1/H)$. Write $v(\alpha)$ for the limiting expected distance per step of the $n$-step lazy walk on the signed generators $1,\alpha,\ldots,\alpha^{n-1}$. The time limit is taken at each fixed unit. Along every such family with $H\to0$,

```math
       (1-o(1))\frac{H}{L}\ \le\ v(\alpha)
                           \ \le\ (3/2+o(1))\frac{H}{L}.
```

The upper estimate has no assumption on $\theta$. If $\theta$ is within $O(\ell)$ of a multiple of $\pi$, then $v(\alpha)\sim H/L$. The same conclusion holds when a bounded positive multiple of $\theta$ is within $O(\ell)$ of a multiple of $2\pi$. For $H<\ln2$ these speeds also hold at the original prime width along sufficiently large reducing primes, by the algebraic norm test. [Walk definition, native concentration, angular covering condition, and prime transfer](escape-speed-with-one-pair-of-nonreal-expanding-conjugates.md)

## A bound in terms of a simultaneous radial and angular step

For a positive integer $q$ let $\omega\in[-\pi,\pi]$ represent $q\theta$ modulo $2\pi$. Write $\delta=\max(q\ell,|\omega|)$ and $J=\ln(1/\delta)$. It suffices to construct a block code whenever $\delta$ is small. Choose the multiple of $q$ given by

```math
             m=q\left\lfloor\frac{J-3\ln J}{q\ell}\right\rfloor,\qquad
             B=r^m,\qquad \ln B=J-3\ln J+O(\delta).
```

We exhibit an invertible real change of primary-plane coordinates and a translated square $Q$ of side bounded above and bounded away from zero absolutely in those coordinates. With $A$ denoting multiplication by $\alpha^m$ in the same coordinates, there is a finite alphabet $\mathcal D$ satisfying

```math
             AQ\ \subseteq\ \bigcup_{d\in\mathcal D}(d+Q),
          \qquad \ln|\mathcal D|\le 2\ln B+O(J^{-2}).
```

Every digit is the sum of two distinct powers with exponents in $[0,m)$. The two slots are chosen from disjoint ranges or from different residue classes in the constructions below. The location of $Q$ need not include zero.

## Uniform local coordinates for two powers

Initially suppose $\omega\ne0$ and put $\kappa=\omega/(q\ell)$. Candidate normalized powers have exponents $j-m$ with $j-m$ a negative multiple of $q$. In the variable $t=(j-m)\ell$ these points on the logarithmic spiral have argument $\kappa t$ modulo $2\pi$.

When $|\kappa|\le1$, use coordinates $(\Re z,\Im z/\kappa)$. The curve of normalized powers becomes

```math
            f_\kappa(t)=e^t(\cos(\kappa t),\,\sin(\kappa t)/\kappa).
```

On fixed neighborhoods of $t_1=-1,t_2=-2$ the curve and its first two derivatives are uniformly bounded, also in the limit at $\kappa=0$. The determinant of the derivative of $(t,u)\mapsto f_\kappa(t)+f_\kappa(u)$ at $(t_1,t_2)$ is

```math
          e^{t_1+t_2}(1+\kappa^2)\,
                 \frac{\sin(\kappa(t_2-t_1))}{\kappa}.
```

Its absolute value has a uniform positive lower bound. The image of two small disjoint parameter intervals therefore contains a ball of uniform positive radius about $f_\kappa(t_1)+f_\kappa(t_2)$. For example, linearize at the center and invert this derivative. The uniformly bounded second derivatives give a contraction for the correction on a sufficiently small parameter ball, uniformly over $\kappa$. Choose a translated closed square $Q$ in this image with an absolute positive margin on all sides. The parameter mesh $q\ell\le\delta$ permits rounding a point in a fixed neighborhood of $Q$ with error $O(\delta)$.

When $|\kappa|\ge1$ use ordinary complex coordinates and parameter $s=|\kappa|t$. The curve is $`g(s)=\exp(s/|\kappa|)\exp(i\,\mathrm{sgn}(\kappa)s)`$. Its first two derivatives are uniformly bounded around $s_1=-1,s_2=-2$; its derivative vectors have determinant of absolute value

```math
            e^{(s_1+s_2)/|\kappa|}(1+|\kappa|^{-2})|\sin(s_2-s_1)|.
```

The same local inverse construction works, now with mesh $|\omega|\le\delta$. In both cases the rounded exponents are valid and distinct once $J$ is large. The two parameter intervals are fixed, disjoint and strictly negative, their mesh goes to zero, and the available lag interval in the corresponding parameter has length at least $m\ell\to\infty$.

Finally suppose $\omega=0$. Let $q_0\mid q$ be the exact order of $e^{i\theta}$. Nonreality gives $q_0\ge3$. Choose $1\le a<q_0$ with $|\sin(a\theta)|\ge1/2$, which is possible among the equally spaced $q_0$ directions. In ordinary coordinates use powers with lags $-hq$ and $-a-h'q$. The continuous model is $e^t+r^{-a}e^{-ia\theta}e^u$ near $t=-1,u=-2$. Since $a\ell\le\delta$, its two derivative vectors have determinant bounded away from zero uniformly. Rounding $t,u$ in steps $q\ell$ gives the same $O(\delta)$ error in the same type of translated square. This includes a purely imaginary $\alpha$.

## An economical cover of the enlarged square

In ordinary coordinates $`\|A\|=B`$ and $`\|A^{-1}\|=B^{-1}`$ for the Euclidean norm. In the rescaled coordinates either norm can grow by an extra factor $O(1+\ln B)$. Indeed the off-diagonal entries of the conjugated rotation have magnitudes at most $|\kappa|$ and $|\sin((m/q)\omega)|/|\kappa|\le m\ell$. The determinant of $A$ is always $B^2$.

Let $Q$ have center $c$ and side $a_0$, and take a square grid of side $(1-\eta)a_0$ with $\eta=C_0/J^2$. Keep all cells meeting $AQ$. If $z$ is such a cell center, then $A^{-1}(z-c)$ is within $O((1+\ln B)/B)$ of $Q$, because $z$ is within a bounded distance of $AQ$ and $c$ stays bounded. For large $J$ it has a preimage in the two fixed parameter ranges above. Upon rounding both parameters, and applying $A$, one obtains the primary reading $d$ of two actual block powers with

```math
                   |d-(z-c)|\ \ll\ B(1+\ln B)\delta\ \ll\ J^{-2}.
```

Choose the absolute constant $C_0$ to make this error at most $\eta a_0/2$ in each coordinate. Then $d+Q$ covers the entire grid cell. The retained cells have disjoint interiors and their union lies in a fixed-radius neighborhood of $AQ$. The area of this neighborhood is $B^2a_0^2+O(B(1+\ln B)+1)$ by the perimeter bound for a parallelogram. Dividing by their common area gives at most $B^2(1+O(J^{-2}))$ cells. Keep one digit for each center, dropping duplicates. This proves the asserted cover.

## Speed consequence

We recall the counting argument to specify how it applies to a translated square and two sites per digit. Write $M=\lfloor n/m\rfloor$. Two fixed nonparallel powers, multiplied by $\alpha^{mM-K}$ with $K$ sufficiently large depending on $\alpha$ and $Q$, allow an integer top adjustment sending the normalized target into $Q$. Indeed the scaled fundamental parallelogram of their lattice can be made smaller than the inscribed radius of $Q$. Subtract the lattice vector nearest to the target minus the center of $Q$ in this basis. The required integer coefficients have bounded expected absolute value for fixed $\alpha$ by geometric summation and grow at most polynomially in $n$ on every possible walk. For large $n$ the two generators used lie in the allowed width. Iterating the cover approximates the remaining expanding reading to bounded error with one block digit on each of $M$ successive blocks.

The native maximum endpoint probability is at most $\exp[-nH(1-Ce^{-c/H})]$ for absolute $C,c>0$ at small $H$, using progression Hölder and discrete Gaussian sums. The estimate allows two conjugates whose powers coincide, by the relative-degree grouping in that proof. Lattice packing bounds the number of native endpoints in any bounded primary box by a polynomial in $n$ depending on $\alpha$, because all remaining embeddings of the input walk are bounded by $n$. For independent uniform choices from the block alphabet, each unit-circle contribution has norm at most two in the gauge of the closed symmetric convex hull of the neutral power orbit. The mean sum over blocks is bounded at each fixed source by geometric summation since no neutral conjugate is a root of unity. Hoeffding's inequality and a fixed finite dual norm net show that the number of strings of neutral gauge greater than $\epsilon M$ is at most $C_\alpha|\mathcal D|^M e^{-c_1\epsilon^2M}$ for an absolute $c_1>0$ and sufficiently large $M$. With no neutral conjugates this bad set is empty. Consequently at $\epsilon=C_1/J$, with $C_1$ sufficiently large, the probability of an approximation with such a large neutral contribution tends to zero. Here the logarithmic alphabet excess is $O(J^{-2})$ and the loss from the peak estimate is $O(e^{-c/H}\ln B)=o(J^{-2})$, since $J\le\ln(1/\ell)$.

The usual neutral correction uses $O(\epsilon M)+o_\alpha(n)$ additional steps in expectation. More explicitly, a finite list of sufficiently late powers has symmetric neutral convex hull containing half the entire orbit hull. Round coefficients of a convex combination using these powers, choosing their indices large enough that their contributions at every contracting place cost arbitrarily little after conversion back to the fixed power basis. The resulting expanding-plane error is $O_\alpha(n)$. The same block code repairs it to bounded error in $O_\alpha(\ln(2n))$ positions: choose a power of $A$ with least singular value larger than a fixed multiple of $n$, make a bounded top adjustment to center the target in its translated square, and iterate. The neutral and contracting costs of this last logarithmic correction are $O_\alpha(\ln(2n))$. The residual in all embeddings is converted to an exact integral representation in the original power basis. The input neutral fluctuation has expected size $O_\alpha(\sqrt n)$, and the input and coded contracting coordinates have bounded expected size by geometric summation. The bad event costs at most $n$ steps. These are the same estimates as for the one-site block code. [Neutral correction with a convex hull and a finite power basis](the-leading-escape-speed-at-salem-numbers-near-one.md#correcting-the-approximation-in-the-order)

We obtain $v(\alpha)\le(2+O(1/J))/m$. If $q$ is bounded and $|\omega|=O(\ell)$, this already gives $J=L+O(1)$ and upper leading coefficient one. The lower bound follows from the same native peak and the free signed word-ball count.

## Choosing between one and two powers

Apply Dirichlet approximation with denominator bound $\lceil H^{-2/3}\rceil$. After reducing the resulting fraction there are coprime integers $a,q$ with $1\le q\le\lceil H^{-2/3}\rceil$ and $|q\theta-2\pi a|\ll H^{2/3}$. If $q\le H^{-1/3}$, the preceding two-power construction has $\delta\ll H^{2/3}$, so $J\ge2L/3-O(1)$. Then $mH\ge4L/3-O(\ln L)$, giving the upper bound $(3/2+o(1))H/L$.

Otherwise every run of $q$ consecutive angles is an $O(H^{1/3})$-net of the circle. Indeed, apart from a common rotation, the angles lie within $O(H^{2/3})$ of the full equidistributed $q$-grid, whose spacing is $2\pi/q\ll H^{1/3}$. Across such a run the relative radial variation is $O(q\ell)=O(H^{1/3})$.

Use a new block length $m=\lfloor(L/3-2\ln L)/\ell\rfloor$, $B=r^m$. In ordinary coordinates take $Q=[-0.6,0.6]^2$. Tile the plane using squares of side $1.2(1-\eta)$ centered at the corresponding multiples of that side in both coordinates, where $\eta=C_2/L^2$. Keep cells meeting $\alpha^m Q$. Their number is at most $B^2(1+O(\eta+1/B))$ by area and perimeter. The zero cell uses the zero digit. Every other retained center has modulus between $1.1$ and $0.9B$ for small $H$. Around its logarithmic radial index one can choose $q$ consecutive exponents in $[0,m)$, since the margins in radial log scale are bounded below by positive constants and $q\ell\to0$. One power in that window has the right angle to $O(H^{1/3})$ and the right radius to relative error $O(H^{1/3})$. Its absolute error is $O(BH^{1/3})=O(L^{-2})$, so for large enough $C_2$ its translate of $Q$ covers the cell. The same counting and correction argument now uses **one** occupied site per block. It gives $v(\alpha)\le(1+O(1/L))/m\le (3/2+o(1))H/L$.

The constants in the two Dirichlet cases are absolute. All width thresholds may depend on the unit. The positive Mahler gap remains open.
