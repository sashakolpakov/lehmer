# Transferring moments from a zonotope to lattice subsets

Under the hypotheses below, leading moment exponents are preserved when we retain only a fraction $`e^{-o(d)}`$ of the lattice points of a zonotope and project away $`o(d)`$ dimensions. The proof handles general centrally symmetric convex bodies. In particular it allows fundamental cells whose individual edge lengths are large.

## The transfer theorem

Let $`d\to\infty`$ and let $`Z\subset\mathbb R^d`$ be a convex body symmetric about zero. Write $`B_d`$ for the Euclidean unit ball and $`V_d=|\sqrt d B_d|`$. By a common scaling of all objects suppose

~~~math
        |Z|=V_d e^{o(d)},\qquad
        \mathbb E h_Z(u)\le (1+o(1))\sqrt d ,                        \tag{1}
~~~

where $`h_Z(u)=\sup_{z\in Z}\langle u,z\rangle`$ and $`u`$ is uniform on the unit sphere. Equivalently the volume radius and mean support may be compared at another common radius before scaling. No separate ball intersection assumption is needed.

Let $`\Lambda`$ be a full lattice, $`F`$ a centered fundamental parallelepiped of volume $`v`$, and $`B`$ a finite subset of $`\Lambda`$ in a translate of $`Z`$. Suppose

~~~math
              |Z+F|\le e^{o(d)}|Z|,\qquad
                       |B|\ge e^{-o(d)}|Z|/v .                        \tag{2}
~~~

Use cardinality for finite sets. Let $`\pi`$ be a real linear map whose kernel has dimension $`a=o(d)`$, including the identity case. The image $`\pi\Lambda`$ need not be discrete.

For a fixed integer matrix $`A`$ mapping $`\mathbb Z^r`$ onto $`\mathbb Z^k`$, $`1\le k\le r`$, and a finite set $`D`$, take independent uniform inputs from $`D`$ and denote the probabilities of their $`A`$-outputs by $`p_D(y)`$. Each row acts on the $`r`$ input vectors by ordinary linear combination. For every fixed $`t>0`$ the **distinct** projected points satisfy

~~~math
 \begin{aligned}
 I_{A,t}(\pi B)&=|\pi B|^{k(t-1)}\sum_y p_{\pi B}(y)^t
                        =\exp\big(d\Phi_A(t)+o(d)\big),
 \\ \Phi_A(t)&=\tfrac12\max_{\Gamma\succ0,\ \Gamma_{ii}=1}
           \left(t\ln\det\Gamma+
                      (1-t)\ln\det(A\Gamma A^{\mathsf T})\right).
 \end{aligned}                                                        \tag{3}
~~~

For $`A=(1,-1)`$ this is the moment of intersection fractions, with exponent
$`\ln 2+(t/2)\ln t-((t+1)/2)\ln(t+1)`$. The dimension in (3) is the original $`d`$.

We first prove a Gaussian estimate to find a translated ball, then prove (3) before projection for a slightly more general containment, and finally remove the kernel.

## Finding a ball by Gaussian observations

Suppose $`K`$ is any bounded measurable subset of $`\mathbb R^d`$ with $`|K|=V_d e^{o(d)}`$ and $`\mathbb E h_K(u)\le(1+o(1))\sqrt d`$. There is a translate of the ball of radius $`(1+o(1))\sqrt d`$ meeting $`K`$ in volume at least $`e^{-o(d)}|K|`$. We allow a translate because a small number of exceptional directions can carry a large displacement.

Let $`X`$ be uniform on $`K`$, $`G`$ independent standard Gaussian and $`Y_s=\sqrt s X+G`$. Put

~~~math
  m(s)=d^{-1}\mathbb E\|X-\mathbb E(X\mid Y_s)\|^2,\qquad
  M(s)=\int_0^s m(q)\,dq,\qquad
  J(s)=I(X,Y_s),
~~~

where $`I`$ denotes mutual information in nats. We claim the two inequalities

~~~math
      \left(\int_0^\infty m(s)^2\,ds\right)^{1/2}
            \le \frac{\mathbb E h_K(G)}d,\qquad
                 2J(s)\le d M(s).                                    \tag{4}
~~~

Here are elementary proofs. Fix $`d,K`$ and a finite time $`s>0`$. Use $`N`$ observations $`Y_j'=\sqrt\delta X+G_j`$ with $`\delta=s/N`$ and independent standard noises. An orthogonal change in the first $`j`$ observations leaves one observation at time $`j\delta`$ and independent pure noises. Thus $`m`$ is nonincreasing, and the normalized mean squared error just before observation $`j`$ is $`m_j=m((j-1)\delta)`$. The conditional entropy of that observation, averaged over the past, is at most $`(d/2)\ln(2\pi\mathrm e(1+\delta m_j))`$ by the Gaussian entropy bound at given mean squared error and Jensen. The entropy conditional on $`X`$ is $`(d/2)\ln(2\pi\mathrm e)`$. The chain rule and the limit of the left sums prove the second inequality of (4).

Write $`\widehat X`$ for the conditional mean before step $`j`$ and $`\widehat X'`$ for the one just after it. Couple the centered observation $`Y_j''=Y_j'-\sqrt\delta\widehat X`$ to a standard Gaussian $`W_j`$ conditionally on the past. Choose this coupling using $`Y_j''`$, the past and fresh randomness, matching the common part of the two densities and sampling from the remainder otherwise. Then the $`W_j`$ are independent standard Gaussians. Indeed each conditional Gaussian law is fixed, even given the preceding auxiliary randomness.

Uniformly in the past the conditional law of $`Y_j''`$ differs from standard Gaussian by $`O_K(\sqrt\delta)`$ in total variation, since it is a mixture of translations by bounded multiples of $`\sqrt\delta`$. This estimate follows by integrating the first derivative of the Gaussian density. The fourth moments are bounded at fixed $`d,K`$, so $`\|Y_j''-W_j\|_{L^2}=o(1)`$. Also

~~~math
            \|\widehat X'-\widehat X\|_{L^2}=O_K(\sqrt\delta).
~~~

Indeed at observation $`y`$ the old conditional law is tilted by the exponential of $`\sqrt\delta\langle y,X-\widehat X\rangle-\delta\|X-\widehat X\|^2/2`$. Interpolate the exponent from zero to its value. The derivative of the mean is its covariance with this exponent, bounded in norm by $`O_K(\sqrt\delta\|y\|+\delta)`$ by boundedness of $`K`$. These estimates are uniform in $`j`$ at fixed $`d,K`$. Consequently

~~~math
 \begin{aligned}
 \mathbb E\langle X,W_j\rangle
   &=\mathbb E\langle X-\widehat X,Y_j''\rangle
           +\mathbb E\langle \widehat X'-\widehat X,W_j-Y_j''\rangle
   \\ &=\sqrt\delta\,d m_j+o(\sqrt\delta).
 \end{aligned}
~~~

In the error term we conditioned on the new observation and past, since the coupling uses no other information about $`X`$. Normalize $`\sum_j\sqrt\delta\,m_j W_j`$ by $`(\sum_j\delta m_j^2)^{1/2}`$ to obtain a standard Gaussian. Its expected inner product with $`X`$ is bounded by $`\mathbb E h_K(G)`$. Letting $`N`$ tend to infinity and then $`s`$ to infinity proves (4).

By Stirling, $`\ln V_d=(d/2)\ln(2\pi\mathrm e)+o(d)`$. Applying the Gaussian entropy bound to $`X`$ conditional on $`Y_s`$ gives

~~~math
   \ln|K|-J(s)\le (d/2)\ln(2\pi\mathrm e\,m(s)),\qquad
        m(s)\ge \exp(-\epsilon_d-M(s))
~~~

with $`\epsilon_d\ge0`$ tending to zero, independently of $`s`$. Integration of $`(e^{M(s)})'`$ gives $`M(s)\ge\ln(1+s e^{-\epsilon_d})`$. Therefore

~~~math
         \int_0^\infty\frac{m(s)}{1+s}\,ds
             =\int_0^\infty\frac{M(s)}{(1+s)^2}\,ds
             \ge 1-o(1).
~~~

The Gaussian mean support is at most $`(1+o(1))d`$ by radial independence. By (4) we conclude $`\int_0^\infty(m(s)-(1+s)^{-1})^2\,ds=o(1)`$. Choose $`s=s_d`$ tending slowly to zero with $`m(s)\le1+o(1)`$, for instance by averaging on a shrinking interval. We have $`J(s)\le(d/2)\sqrt s\,\|m\|_2=o(d)`$.

Finally choose $`\eta>0`$ tending to zero slowly enough that $`m(s)\le1+\eta/2`$ and $`(J(s)+1)/\eta=o(d)`$. By Markov's inequality the event $`\|X-\mathbb E(X\mid Y_s)\|^2\le(1+\eta)d`$ has probability $`p\ge\eta/4`$. Under the product of the marginal laws of $`X,Y_s`$ let its probability be $`q`$. Relative entropy on this two-set partition gives $`J(s)\ge p\ln(1/q)-\ln2`$, so $`q\ge e^{-o(d)}`$. Fixing a suitable value of the independent observation proves the ball assertion.

## Coverings and a small part of the cell

For the unprojected conclusion we allow $`B`$ to lie in a union of $`e^{o(d)}`$ translates of $`(1+o(1))Z`$, with the size lower bound in (2). For any fixed $`c>0`$, $`cF`$ is covered by $`e^{o(d)}`$ translates of $`\epsilon Z`$ for some $`\epsilon\to0`$. Indeed $`f(t)=\ln |Z+tF|`$ is concave by Brunn–Minkowski. Hence $`f(t)-f(0)\le t(f(1)-f(0))`$ for $`t\ge1`$. Take a maximal family of points in $`cF`$ whose translates of $`(\epsilon/2)Z`$ have disjoint interiors. The number of points is at most

~~~math
             |Z+(2c/\epsilon)F|/|Z|=e^{o(d)}
~~~

for $`\epsilon`$ tending to zero slowly. The translates of $`\epsilon Z`$ cover by symmetry and maximality. It follows by packing the cells $`b+F`$ that

~~~math
                          |B|=e^{o(d)} V_d/v .                         \tag{5}
~~~

There is a measurable $`F_0\subseteq F`$ of volume $`v_0\ge e^{-o(d)}v`$ in a ball of radius $`o(\sqrt d)`$. For this we cover $`\epsilon Z`$ by $`e^{o(d)}`$ balls of radius $`\sqrt{\epsilon d}`$. Indeed a maximal separated set at this distance, of size $`N\ge2`$, has Gaussian mean support at least $`c_0\sqrt{\epsilon d\ln N}`$ for an absolute $`c_0>0`$, whereas $`\epsilon Z`$ has Gaussian mean support at most $`(1+o(1))\epsilon d`$.

For completeness, if $`x_i`$ are the separated points, the variables $`\langle G,x_i\rangle`$ have expected maximum at least that for independent centered normals of variance $`\epsilon d/2`$. To see this interpolate between the independent normal vector and the inner product vector with weights $`\sqrt{1-s}`$ and $`\sqrt s`$, using independent copies. Apply Gaussian integration by parts to $`b^{-1}\ln\sum_i e^{b z_i}`$ for $`b>0`$. The derivative of the expectation in $`s`$ is $`b/4`$ times the expected sum over $`i,j`$ of the products of the normalized exponential weights times $`\|x_i-x_j\|^2-\epsilon d\,1_{i\ne j}`$. It is nonnegative. Let $`b\to\infty`$. The independent standard normal maximum has expectation $`\gg\sqrt{\ln N}`$ by integrating the density from $`\sqrt{\ln N}`$ to $`\sqrt{\ln N}+1`$ for a single variable and using independence, with the negative part bounded by that of the first variable. Bounded $`N\ge2`$ follows by comparison with two variables. This proves the covering claim and hence the assertion on $`F_0`$ by pigeonholing.

## An upper bound on the discrete moments

Write $`l=r-k`$ and $`L=k+tl`$. Choose a unimodular integer matrix $`W`$ with $`AW=[I_k\ \ 0]`$, using a right inverse over the integers and an integral kernel basis. We view scalar matrices as acting simultaneously in each of the $`d`$ real coordinates.

Write $`N_y`$ for the number of tuples in $`B^r`$ with output $`y\in\Lambda^k`$. Let $`D`$ be a union of $`e^{o(d)}`$ translates of $`(1+o(1))Z`$ containing $`B+cF`$, with $`c`$ at least one and at least the maximum absolute row sum of $`W`$. The covering just proved guarantees this for fixed $`W`$. For real output $`z`$ use the unnormalized density

~~~math
                g_D(z)=\int 1_{D^r}(W(z,\xi))\,d\xi .
~~~

For every $`\eta\in F^k`$ and every tuple $`\mathbf b`$ counted by $`N_y`$, the points
$`\mathbf b+W(\eta,\xi)`$ with $`\xi\in F^l`$ belong to $`D^r`$ and give output $`y+\eta`$. For distinct tuples the corresponding cells in the last $`l`$ coordinates of $`W^{-1}\mathbf b`$ are disjoint up to null sets, since those coordinates lie in $`\Lambda^l`$. Thus $`g_D(y+\eta)\ge N_y v^l`$. Integrating over the disjoint output cells gives

~~~math
            v^L\sum_y N_y^t\le\int g_D(z)^t\,dz .                     \tag{6}
~~~

To bound the right hand side, majorize the product of the $`r`$ indicators by the sum over all choices of one translate per input. Each term gives a translated output density for $`r`$ copies of $`(1+o(1))Z`$, enlarging to a common scale. For $`m`$ nonnegative terms use $`(\sum a_i)^t\le m^{(t-1)_+}\sum a_i^t`$. The [continuous moment upper bound](moments-of-fixed-linear-images-of-distinct-binary-sums.md#absolute-fiber-levels-and-rotations) for this scaled $`Z`$ uses only the mean support and the volume. Thus the right hand side of (6) is at most $`V_d^L e^{d\Phi_A(t)+o(d)}`$. Since $`I_{A,t}(B)=|B|^{-L}\sum_y N_y^t`$, this proves the upper bound using (5).

## A lower bound from a shell of lattice tuples

Keep one part $`B_1`$ of $`B`$ in a single translate of $`(1+o(1))Z`$, with $`|B_1|\ge e^{-o(d)}|B|`$. Translate $`F_0`$ to a set $`F_1`$ in the ball of radius $`o(\sqrt d)`$ around zero. The union $`K=B_1+F_1`$ of disjoint cells up to null sets has volume $`V_d e^{o(d)}`$ and mean support at most $`(1+o(1))\sqrt d`$. The ball assertion gives a center $`z`$ such that

~~~math
              K'=(K-z)\cap (1+o(1))\sqrt d B_d
                      \quad\text{has volume }V_d e^{o(d)}.
~~~

Its standard Gaussian probability is at least $`e^{-o(d)}`$ by the minimum density in this ball.

Take a maximizing correlation matrix $`\Gamma`$ in (3) and put $`Q=A\Gamma A^{\mathsf T}`$. Existence in the positive definite region follows from the [conditional determinant calculation](moments-of-fixed-linear-images-of-distinct-binary-sums.md#the-optimizing-ellipsoid). For a centered Gaussian tuple $`X`$ of covariance $`\Gamma\otimes I_d`$, the [simultaneous Gaussian estimate (8)](moments-of-fixed-linear-images-of-distinct-binary-sums.md#hitting-several-sets-at-once) gives probability at least $`e^{-o(d)}`$ for $`X\in(K')^r`$. We can impose simultaneously

~~~math
           \|\Gamma^{-1/2} X\|^2=rd+o(d),\qquad
                 \|Q^{-1/2}AX\|^2=kd+o(d) .                            \tag{7}
~~~

Indeed the two squared norms have chi-square laws, so for each fixed positive tolerance per dimension the omitted tails are exponentially small. Take the tolerance to zero slowly. On this event the Gaussian density is at most $`V_d^{-r}(\det\Gamma)^{-d/2}e^{o(d)}`$. Each tuple of lattice cells contributes volume at most $`v_0^r`$. Thus the event meets cells of at least

~~~math
                      |B|^r(\det\Gamma)^{d/2}e^{-o(d)}
~~~

distinct tuples $`\mathbf b\in B_1^r`$. Both shell conditions (7) hold at $`\mathbf b-\mathbf z`$, where $`\mathbf z=(z,\ldots,z)`$, after enlarging the errors by $`o(d)`$ since $`F_1`$ is in a ball of radius $`o(\sqrt d)`$.

Write $`n_y`$ for the counts of these tuples by output $`y=A\mathbf b`$. The number of occupied outputs is at most

~~~math
                       |B|^k(\det Q)^{d/2}e^{o(d)} .                  \tag{8}
~~~

Indeed thicken each output by $`F_1^k`$. The resulting disjoint cells up to null sets lie in $`\|Q^{-1/2}(y'-A\mathbf z)\|^2\le kd+o(d)`$ by (7). Its volume is $`V_d^k(\det Q)^{d/2}e^{o(d)}`$ by Stirling. Divide by $`v_0^k`$ and use (5).

For each fixed output the count satisfies

~~~math
            n_y\le |B|^l(\det\Gamma/\det Q)^{d/2}e^{o(d)} .          \tag{9}
~~~

For $`l=0`$ this holds since $`A`$ is unimodular and determines the tuple. Otherwise use the real coordinates of $`\Gamma^{-1/2}(\mathbf b-\mathbf z)`$. The matrix $`Q^{-1/2}A\Gamma^{1/2}`$ has orthonormal rows, so by subtraction in (7) the squared norm after projection onto its kernel is $`ld+o(d)`$. Write $`W_0`$ for the last $`l`$ columns of $`W`$. Thicken each tuple in this fiber by $`W_0 F_1^l`$, preserving the output. The cells remain disjoint up to null sets as in (6), and the projected squared norms are at most $`ld+o(d)`$. The map $`\Gamma^{-1/2}W_0`$ onto the kernel has volume multiplier $`(\det Q/\det\Gamma)^{1/2}`$ per scalar coordinate. Indeed $`\Gamma^{-1/2}W`$ has absolute determinant $`(\det\Gamma)^{-1/2}`$, and in orthonormal coordinates beginning with the rows of $`Q^{-1/2}A\Gamma^{1/2}`$ its top block is $`[Q^{-1/2}\ \ 0]`$. The components perpendicular to the kernel are fixed throughout a fiber. Dividing the volume $`V_d^l e^{o(d)}`$ of the projected ball by the transformed cell volume proves (9).

For $`t\ge1`$ apply Hölder to the total count $`\sum n_y`$ and (8). For $`0<t<1`$ multiply each positive $`n_y`$ by the lower bound on $`n_y^{t-1}`$ from (9). In either case

~~~math
 |B|^{-L}\sum_y N_y^t
   \ \ge\ |B|^{-L}\sum_y n_y^t
   \ \ge\ (\det\Gamma)^{td/2}(\det Q)^{(1-t)d/2}e^{-o(d)}.
~~~

This proves (3) before projection. The input, output and fiber thickenings retained a fraction at least $`e^{-o(d)}`$ of the corresponding fundamental volumes.

## Removing a kernel of small dimension

Return to $`B`$ in a single translate of $`Z`$ as in (2). Let $`U=\ker\pi`$, $`C=2Z\cap U`$, $`L_0=C\cap\Lambda`$ and $`R=|L_0|\ge1`$. Every fiber of $`B`$ over $`\pi B`$ has at most $`R`$ points, by taking differences from one of its points. Choose one representative $`b_z\in B`$ for each $`z\in\pi B`$ and set

~~~math
                    B'=\bigcup_{z\in\pi B}(b_z+L_0).
~~~

Thus $`|B'|=R|\pi B|\ge|B|`$. For any fixed $`c>0`$, $`cC`$ can be covered by at most $`(1+4c/\epsilon)^a`$ translates of $`\epsilon Z`$ with centers in $`U`$. Indeed take a maximal packing with centers in $`cC`$ of translates of $`(\epsilon/4)C`$ in $`U`$, then double their radii. The packing bound follows by volume in $`U`$, also with the evident interpretation at $`a=0`$. Choose $`\epsilon\to0`$ slowly enough that $`a\ln(1/\epsilon)=o(d)`$. This proves the required union containment for $`B'\subseteq B+C`$. Hence (3) before projection applies to $`B'`$.

Uniform inputs on $`B'`$ project to uniform inputs on $`\pi B`$. Fix any occupied projected output $`y`$ and consider the conditional law $`q_y`$ of the full $`A`$-output above it. Its support size is at most $`e^{o(d)}R^k`$. Indeed differences of full outputs above $`y`$ have each component in $`\Lambda\cap cC`$ for $`c=3\max_i\sum_j |A_{ij}|`$, since $`B'`$ lies in a translate of $`3Z`$. Cover $`cC`$ by at most $`(1+4c)^a`$ translates of $`C/2`$ as just proved. In each translate there are at most $`R`$ lattice points by subtraction.

Every atom of $`q_y`$ is at most $`R^{-k}`$. Even conditional on the entire projected input tuple, the inputs have independent uniform offsets in $`L_0`$. Fix all offsets except at $`k`$ columns forming an invertible submatrix of $`A`$. A specified full output determines these last $`k`$ offsets. Averaging proves the atom bound. Together the two bounds give

~~~math
                       \sum_w q_y(w)^t=R^{k(1-t)}e^{o(d)}
~~~

uniformly, by Jensen and the bound on the largest atom. Summing with weights $`p_{\pi B}(y)^t`$ and using $`|B'|=R|\pi B|`$ gives $`I_{A,t}(B')=e^{o(d)}I_{A,t}(\pi B)`$, as required.
