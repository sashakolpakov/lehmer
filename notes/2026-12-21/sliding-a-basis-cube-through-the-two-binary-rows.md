# Sliding a basis cube through the two binary rows

## A bound at the given length

Let $\beta$ be a nontorsion algebraic unit of degree $d$ and log Mahler measure $H$. For $m\ge2$ put

~~~math
 \begin{gathered}
 B=\sum_{a=0}^{m-1}\{0,\beta^a\},\qquad
 S=\ln|B|,\qquad s=S/m,\qquad f_j=\ln\frac{|B+\beta^jB|}{|B|},
 \\ r=1-1/m,\qquad F=\frac{\sum_{j=1}^m r^{j-1} f_j}
                           {\sum_{j=1}^m j r^{j-1}},
 \qquad \Lambda=f_m,\qquad D=mF-\Lambda .
 \end{gathered}
~~~

Assume $s\le\rho$ for a sufficiently small absolute constant $\rho>0$. Write

~~~math
 \Psi(j)=\sum_\sigma \ln(1+\exp(-j|\ln|\sigma\beta||)),\qquad
 N_h=\#\{\sigma:e^{-1/h}\le|\sigma\beta|\le e^{1/h}\}
~~~

over all embeddings of $\mathbb Q(\beta)$, counting both members of a complex pair.

**Theorem.** The projection quantity $E$ defined below satisfies $0\le E\ll d\ln(2d)$. At every shift in the indicated range,

~~~math
 \boxed{\displaystyle f_j\ge jH+\Psi(j)-\frac{dS+jE}{m-d+1-j}
                    \qquad(1\le j\le m-d).}                         \tag{1}
~~~

Consequently for an absolute $C$,

~~~math
 \sum_{j\le m/2}\left(\Psi(j)-Cds-C\frac jm d\ln(2d)\right)_+
                   \ll mD,\qquad
 \boxed{\displaystyle N_m\ll ds+\sqrt{D d\ln(2d)}.}                  \tag{2}
~~~

In particular if $`N_m\ge\lambda d`$ with $`0<\lambda\le1`$ and $s\le c\lambda$ for a sufficiently small absolute $c$, then $D\gg\lambda^2 d/\ln(2d)$. This gives a lower bound **at one length** and allows the degree to vary. For limits at a fixed unit see [the neutral gain in an overlap](the-neutral-gain-in-an-overlap-of-two-ordinary-binary-sums.md#the-abel-deficit).

## A fundamental cell at a moving position

The first $\min(d,m)$ powers are independent over the rationals, so $d\le S/\ln2$ and $d\le m/4$. By the [contracting volume estimate (5) and its converse](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain), $H\le s$. In particular $d$ can be required to exceed any fixed absolute threshold by decreasing $\rho$. Indeed for bounded degree and $H\le1$ the coefficients of the minimal polynomial are bounded, and each nontorsion unit has $H>0$.

Use the real embedding space with one block of dimension $`d_i=1`$ for each real place and one of dimension $`d_i=2`$ for each complex pair, using ordinary plane coordinates. Write $`\pi_i`$ for the projections, $`r_i=|\sigma_i\beta|`$ for the moduli, and $T$ for multiplication by $\beta$. Identify the order $\mathbb Z[\beta]$ with its embedded lattice, of covolume $\Delta$. Define

~~~math
 Z_n=\sum_{a=0}^{n-1}[0,\beta^a],\qquad
 U_i=\ln\mathop{\mathrm{vol}}_{d_i}(\pi_i Z_m),\qquad
 E=\sum_i U_i-S-\ln\Delta .
~~~

The segments here are real segments. Put $`P_u=T^u Z_d`$. Since $\beta$ is a unit, each $`P_u`$ is a closed fundamental parallelepiped, with overlaps of lattice translates confined to their boundaries.

For $0\le u\le m-d$ take $B^{(u)}$ to be the binary sums with the $d$ positions beginning at $u$ omitted. Set

~~~math
 A_u=B^{(u)}+P_u\subseteq Z_m,\qquad
 \delta_u=S-\ln|B^{(u)}|,\qquad
 \ln\mathop{\mathrm{vol}} A_u=S+\ln\Delta-\delta_u .
~~~

We have

~~~math
                       \sum_{u=0}^{m-d}\delta_u\le dS.               \tag{3}
~~~

Indeed choose a uniform element of $B$ and represent it by its lexicographically first word. Let $`e_a`$ be the conditional entropy of bit $a$ given all earlier bits, using natural logarithms. Their sum is $S$. After any deletion the retained bits are the lexicographically first representation of their partial sum on the retained sites, by replacement. Their joint entropy is at most the log size of that partial sumset and is at least the sum of the retained $`e_a`$ by conditioning. Thus $`\delta_u`$ is at most the sum of $`e_a`$ on the deleted interval. Each bit occurs in at most $d$ intervals.

The two cells can be placed at exactly the same sites after shifting. For $0\le u\le m-d-j$,

~~~math
                   A_{u+j}+T^j A_u\subseteq B+\beta^j B+P_{u+j}.     \tag{4}
~~~

Indeed $`P_{u+j}+T^jP_u=2P_{u+j}`$ is the union of translates of $`P_{u+j}`$ by the vertices of that cell, since $`[0,2]=\{0,1\}+[0,1]`$. Use the vertex to restore the deleted bits of the first row. The right side of (4) has log volume $`S+f_j+\ln\Delta`$.

## A volume inequality by conditional entropies

Order the blocks once and for all. For a uniform point of a bounded finite union $A$ of full-dimensional closed polytopes, write $`h_i(A)`$ for the differential entropy of block $i$ conditional on the preceding blocks. Equivalently it is the difference of the entropies of successive prefixes, with entropy zero at the empty prefix. Each marginal density is bounded and has bounded support, so these numbers are finite. Then

~~~math
       \sum_i h_i(A)=\ln\mathop{\mathrm{vol}} A,\qquad
       h_i(A)\le U_i\quad\text{if }A\subseteq Z_m .
~~~

For the latter inequality use the maximum entropy of a density supported in $`\pi_i Z_m`$. For another such union $C$, any $`0<\theta_i<1`$, and $`h_2^*(t)=-t\ln t-(1-t)\ln(1-t)`$, we have

~~~math
 \ln\mathop{\mathrm{vol}}(A+C)\ge
 \sum_i\left((1-\theta_i)h_i(A)+\theta_i h_i(C)
                              +d_i h_2^*(\theta_i)\right).           \tag{5}
~~~

Here are details for this form of the volume inequality. First suppose both sets are finite unions of axis-parallel grid cubes. Generate uniform points of $A$ and $C$ from the **same** uniform point of the unit cube by successive scalar conditional quantiles in coordinate order. Each conditional density is piecewise constant, depending on the preceding coordinates only through their grid cells. Thus, outside finitely many boundaries, each map is affine on finitely many pieces with triangular derivative and positive diagonal. For a coordinate with conditional density $g$ its diagonal entry is $1/g$ at the resulting point, so the expectation of its logarithm is the corresponding conditional differential entropy.

The sum map is injective off the boundaries. At the first differing input coordinate both conditional quantiles are strictly increasing for the common preceding input. Its image is in $A+C$. Integrating its Jacobian over the common subdivision and using Jensen's inequality bounds $`\ln\mathop{\mathrm{vol}}(A+C)`$ below by the expected log Jacobian. At each coordinate in block $i$ with diagonal entries $a,b$ use

~~~math
            \ln(a+b)\ge (1-\theta_i)\ln a+\theta_i\ln b+
                                                h_2^*(\theta_i).
~~~

Summing proves (5). For general polytopes approximate each union from inside by grid cubes with mesh tending to zero. The volumes converge since the boundaries have measure zero. All prefix densities converge in $L^1$ by integration and are uniformly bounded on a fixed bounded box. Their entropies converge by continuity of $t\ln t$ on the bounded density range with value zero at zero. The approximating sums are contained in $A+C$, proving (5).

## Summing the marginal deficits

Apply (5) in (4) with $`A=A_{u+j}`$ and $`C=T^j A_u`$. The block diagonal change of variables on every prefix gives $`h_i(C)=h_i(A_u)+j d_i\ln r_i`$. Choose $`\theta_i=r_i^j/(1+r_i^j)`$. Then

~~~math
 \sum_i d_i(\theta_i j\ln r_i+h_2^*(\theta_i))
      =\sum_i d_i\ln(1+r_i^j)=jH+\Psi(j).
~~~

Put $`e_{u,i}=U_i-h_i(A_u)\ge0`$. Their sum over $i$ is $`E+\delta_u`$. Thus

~~~math
 f_j\ge jH+\Psi(j)+E-
             \sum_i\left((1-\theta_i)e_{u+j,i}+\theta_i e_{u,i}\right).
~~~

On summing over the $m-d+1-j$ possible $u$, each deficit occurs with total weight at most one. By (3) the total subtracted is at most $(m-d+1)E+dS$. This proves (1).

## Projection volumes and the endpoint

We check the bounds

~~~math
              0\le E\ll d\ln(2d),\qquad
              \Lambda\le mH+E+O(d).                                 \tag{6}
~~~

Write $\nu$ for the number of unit-circle conjugates. The geometric sum bound on each projection and the [close-pair bound (4)](a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-cost-of-close-pairs) give

~~~math
                 \sum_i U_i\le mH+\nu\ln m+O(d\ln(2d)).
~~~

Indeed the projected radius is at most $`\max(1,r_i)^m`$ times $m$ for a neutral place and times $`(1-e^{-|\ln r_i|})^{-1}`$ otherwise. The [uniform count (1)](a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums) gives $S=mH+\nu\ln m+O(d\ln(2d))$. Also $\Delta\ge 2^{-d/2}$ by the discriminant formula. This proves the upper bound on $E$.

For the endpoint attach $`P_0`$ to each distinct value in $B+\beta^mB$. These cells lie in $`Z_{2m}+P_0\subseteq 2Z_{2m}`$. For every place,

~~~math
  \mathop{\mathrm{vol}}_{d_i}(\pi_i Z_{2m})\ll
       \max(1,r_i)^{md_i}\mathop{\mathrm{vol}}_{d_i}(\pi_i Z_m).         \tag{7}
~~~

For a real interval this follows by geometric summation. For a complex place let $`r_i=R`$ and $`\phi=\arg\sigma_i\beta`$. The projected area at length $n$ equals

~~~math
        \sum_{\substack{a\ge0,\ k\ge1\\ a+k\lt n}}
                        R^{2a+k}|\sin(k\phi)|.
~~~

This is the zonotope volume formula, the sum of absolute full minors of its list of generators. The formula follows by adding the segments one at a time, since adding a segment increases volume by its length times the orthogonal projection volume perpendicular to it, and then inducting on dimension. Reversing the list replaces $R$ by $1/R$ and contributes a factor $R^{2(n-1)}$. It suffices to compare lengths $2m$ and $m$ for $R\le1$.

Write $k$ as a sum of three nonnegative integers differing by at most one. Bound $`|\sin(k\phi)|`$ by the sum of $`|\sin(l\phi)|`$ over these three parts $l$. For each positive part, $a'=\lfloor a/3\rfloor$ satisfies $`a'+l<m`$ for $m\ge 2$ and $`a+k<2m`$. Also $R^{2a+k}\le R^{2a'+l}$. Each pair $(a',l)$ occurs a bounded number of times, proving (7) even for thin planar projections. Multiplying (7) and using the cell volumes proves the endpoint bound in (6).

### The sign of the projection quantity

The inclusion $`A_u\subseteq Z_m`$ by itself gives $`E\ge-\delta_u`$. We give the extra volume comparison needed for the sign. In fact the separate projections have a joint loss of order at least $d\ln(2d)$ for sufficiently small $\rho$.

Fix $\epsilon=2^{-100}$ and take $\rho\le\epsilon$. Since $`\sum_i d_i|\ln r_i|=2H`$ and each $`|\ln r_i|\le H`$, at least half the conjugates satisfy $`|\sin(\arg\sigma\beta)|\ge\epsilon`$. Otherwise at least $d/4$ of them lie within $4\epsilon$ of the same sign of $1$. The product of pair distances is then at most

~~~math
                 (8\epsilon)^{\binom{\lceil d/4\rceil}{2}}
                          3^{\binom d2}<1
~~~

for large $d$, contrary to the nonzero integer discriminant.

Keep those complex pairs away from the real axis. By the close-pair bound above we may discard the ones with $`0<|\ln r_i|<d^{-C_0}`$, still retaining $\gg d$ pairs for a sufficiently large absolute $`C_0`$. Separate the neutral places, and group the rest by expansion or contraction and by dyadic ranges $[L,2L)$ of

~~~math
                        L_i=\min(m,1/|\ln r_i|).
~~~

For the neutral group set $`L_i=L=m`$. There are $O(\ln(2d))$ groups. In an expanding group reverse the list and scale each complex coordinate by $`(\sigma_i\beta)^{1-m}`$. This changes the joint and product volumes by the same factor. The generators in every group now have coordinate magnitudes $`e^{-a|\ln r_i|}`$ for $`0\le a<m`$.

In a group of $k$ places the product of the separate areas is at least $(cL^2)^k$. Indeed in the area formula keep $`0\le a< L/4`$, $1\le l\le L/4$ in place of $k$ there. The weights are bounded below and the sum of the sines in absolute value is $\gg L$ because
$`|\sin(l\phi)|+|\sin((l+1)\phi)|\ge|\sin\phi|\ge\epsilon`$.
Here $L$ is large by our choice of $\rho$. In contrast the joint $2k$-dimensional volume is at most

~~~math
 \frac{1}{(2k)!}
 \left(\sum_{a=0}^{m-1}e\sqrt{k}\,e^{-a/(2L)}\right)^{2k}
                              \le (C L^2/k)^k .
~~~

Indeed the summands bound the column norms, also when $`L_i=m`$. Apply Hadamard to the full minors and sum over unordered choices of columns.

The ratio of the joint volume to the product is thus at most $(C'/k)^k$, and always at most one. Groups with $`k<\sqrt d`$ account for only $O(\sqrt d\ln(2d))$ places. Bounding $`\mathop{\mathrm{vol}}Z_m`$ by the product of the group volumes and the individual volumes of all unused places gives

~~~math
             \ln\mathop{\mathrm{vol}}Z_m\le\sum_i U_i-c' d\ln(2d).
~~~

On the other hand (3) gives some $`A_u\subseteq Z_m`$ of log volume at least $S+\ln\Delta-O(ds)$. This proves $E\ge c'd\ln(2d)-O(ds)\ge0$ for sufficiently small $\rho$.

## Consequences for the finite Abel defect

Complementing the bits makes $-B$ a translate of $B$. Thus [Ruzsa's triangle inequality](the-abel-bound-for-two-rows-without-a-prefix-condition.md#repeating-a-small-increase) gives both $`f_{i+j}\le f_i+f_j`$ and $`f_{i-j}\le f_i+f_j`$ for $i>j\ge1$, with the first inequality also for $i=j$. By the [finite Tauberian inequality (3) and the proof of (4)](an-integer-denominator-for-a-small-abel-average-at-double-length.md#a-finite-tauberian-inequality-for-subadditive-sequences) at endpoint $m$ we have

~~~math
 D\ge0,\qquad
       \sum_{1\le j\le m/2}(f_j-jF)_+\ll mD,\qquad
                  f_1\le F+O(\sqrt{D mF}).                          \tag{8}
~~~

Indeed for $D/(mF)\le1/2$ the sum is the positive-part bound there with $\delta=D/(mF)$. Otherwise use $`\sum_{j=1}^m f_j\le e m^2 F`$ and $`f_1\le12mF`$, the latter by averaging $`f_1\le f_j+f_{j+1}`$.

For $j\le m/2$ the denominator in (1) is at least $m/4$. Subtract $jF=j(\Lambda+D)/m$ and apply (6) to get

~~~math
 f_j-jF\ge\Psi(j)-Cds-C\frac jm d\ln(2d)-\frac jm D.
~~~

Taking positive parts and using (8) proves the sum bound in (2).

For completeness, the smallest shift ensures that an optimizing interval contains an integer. Since $\beta$ is a unit, $`H+\Psi(1)=\sum_i d_i\ln(1+r_i)\ge d\ln2`$ by $`1+r_i\ge2\sqrt{r_i}`$. Thus (1) gives $`f_1\ge d\ln2-O(ds)`$, using $\ln(2d)\ll S$. Also $mF\ll S$ since $`f_j\le S`$. Hence (8) gives

~~~math
                        D\gg d^2/S.                                 \tag{9}
~~~

More generally for $1\le h\le m$ and any integer $1\le J\le\min(h,m/2)$ the first $J$ terms of $\Psi$ are each at least $`N_h\ln(1+e^{-1})`$. Thus

~~~math
              N_h\ll ds+\frac Jm d\ln(2d)+\frac{mD}{J}.
~~~

Put $X=m\sqrt{D/(d\ln(2d))}$. By (9), $X^2\gg md/\ln(2d)$, so $X\ge1$. If $X>m/2$, the trivial $`N_h\le d`$ already gives $`N_h\ll\sqrt{Dd\ln(2d)}`$. Otherwise take $J=\lfloor\min(h,X)\rfloor$. This gives

~~~math
                 N_h\ll ds+\sqrt{Dd\ln(2d)}+(m/h)D.
~~~

At $h=m$ in the second case the last term is absorbed by the square root. This proves (2).

## At every prime with a sublinear defect

Take an $m$-bit prime, $y=z^b$ in its multiplicative group with $b\ge1$ and $y$ of order at least $m$. Form $B,S,s$ at $y$ in the field and put $`g_j=\ln(|B+z^jB|/|B|)`$. Suppose $s\le\rho$ and, for fixed $A>0$ and $`0\le\theta<1`$,

~~~math
 D_b=bm\frac{\sum_{j=1}^m r^{j-1}g_j}{\sum_{j=1}^m j r^{j-1}}
                  -g_{bm}\le A m^\theta .
~~~

For all sufficiently large $m$ the [small-defect lifting theorem (2)](the-freiman-dimension-and-the-degree-at-small-abel-defect.md) gives a nontorsion unit $\beta$ reducing to $y$, with $H\le s$ and $`d\ll_A m^{(1+\theta)/2}/b`$. The binary count and all the native two-row counts at shifts $1\le j\le m$ agree with their characteristic-zero values. Indeed the log absolute norm of any nonzero difference in one of these readings is at most $`d\ln(4m)+2mH<\ln p`$. A vanishing residue would make the norm divisible by $p$.

Thus the native $`f_j`$ equal $`g_{bj}`$ throughout $1\le j\le m$, including $`\Lambda=g_{bm}`$. Since $`g_{bj}\le b g_j`$ by the triangle inequality, the native defect satisfies $`D\le D_b`$. In particular (2) holds with $`D_b`$ on its right sides, uniformly in $b$. For a lift with $`N_m\ge\lambda d`$ and $s\le c\lambda$ this implies

~~~math
                       D_b\gg \lambda^2 d/\ln(2d).
~~~

There are no prime exclusions in this implication. Thus along a sequence with $s\to0$ and bounded $`D_b`$ the proportion $`N_m/d`$ must tend to zero, since $d\to\infty$. The result leaves open the behavior when too few conjugates lie in the indicated annulus.
