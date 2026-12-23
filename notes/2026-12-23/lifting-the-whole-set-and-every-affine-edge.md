# Lifting the whole set and every affine edge

Let $m$ tend to infinity, let $p$ be an odd prime with

~~~math
                        \ln p\gg m(\ln m)^4 ,
~~~

and let $`C\subseteq\mathbb F_p`$ contain zero, with $`k=|C|\le 2^m`$ and $`K=|C+C|/k\le 2m`$. Put $r=\max(1,\ln(3K)\ln\ln(3K))$. Suppose $x\ne0$ is a root modulo $p$ of a monic irreducible integer polynomial $F$ with

~~~math
             d=\deg F=O(\ln m\ln\ln m),\qquad H=\ln M(F)=O(1).
~~~

Let $\alpha$ be any complex root. We will use this with the [polynomial forced by many paths](low-degree-from-many-affine-paths-in-a-set-of-small-doubling.md#a-polynomial-of-small-degree-and-controlled-measure), after bounding its measure.

## Simultaneous preservation

**Theorem.** For all sufficiently large $m$ there is an injection $f:C\longrightarrow\mathbb Q(\alpha)$ with $f(0)=0$ having the following property. For any $`y_i\in C`$, including repetitions, and integer polynomials $`P_i,P_0`$ of degree at most $(\ln m)^2$ with total coefficient one-norm at most $m^3$, we have

~~~math
   \boxed{\displaystyle
        P_0(x)+\sum_i P_i(x)y_i=0\bmod p
                \quad\Longleftrightarrow\quad
        P_0(\alpha)+\sum_i P_i(\alpha)f(y_i)=0.}                       \tag{1}
~~~

In particular $`|tC|=|t f(C)|`$ for $2t\le m^3$, and the labeled graphs $y\mapsto xy+\xi$ in $C$ and $u\mapsto\alpha u+\xi$ in $f(C)$ agree for every integer $`|\xi|\le m`$. Paths of any length are preserved. The map is used on one set at a time.

## A short list of generators

We first show that $C$ lies in the set of signed subset sums of at most

~~~math
                            O(m+Kr)                                  \tag{2}
~~~

residues. Use [Raghavan's Theorem 1.4 and Question 1.2](https://arxiv.org/pdf/2512.11217v2#page=2) as in the [convex progression estimate (3)](low-degree-from-many-affine-paths-in-a-set-of-small-doubling.md#a-common-sequence-of-translates). For some integer $h=O(r)$ with $h\ge1$, at least $k e^{-h}$ elements of $C$ belong to a single translate of $B=\phi(Q\cap\mathbb Z^a)$, where $a\le h$, $`|B|\le k e^h`$, $Q$ is a symmetric convex body and $\phi$ is additive. The subgroup is trivial by size. Call this subset $Y$.

Take a maximal list $\Lambda\subseteq C$ such that **no nonzero choice of signs** in $`\{-1,0,1\}^{\Lambda}`$ has sum in $B-B$. If $`u=|\Lambda|\ge h`$, the translates of $Y$ by the sums of the $h$-element subsets of $\Lambda$ are pairwise disjoint. Hence

~~~math
        (u/h)^h k e^{-h}\le\binom uh |Y|
                   \le |(h+1)C|\le kK^{h+1}.
~~~

The last inequality follows by [iteration on a subset of minimum expansion](one-orbit-intersection-versus-one-repeated-sumset.md#a-single-length-using-just-doubling-and-random-paths). Increase $h$ to be at least $\ln(2K)$ at the start, retaining $h=O(r)$. Thus $u=O(Kr)$ also when $`u<h`$. By maximality every element of $C$ is a signed sum on $\Lambda$ plus an element of $B-B$.

Choose a maximal dissociated subset of $B-B$, meaning one with distinct ordinary binary subset sums. Its size $v$, if positive, satisfies

~~~math
                   2^v\le |v(B-B)|\le(4v+1)^a k e^h .
~~~

It follows that $v=O(m)$, since $h=O(\ln m\ln\ln m)$ and $\ln(4v+1)/v$ decreases for $v\ge1$. By maximality every element of $B-B$ is a signed sum on this second list. Keep the two lists separate even at common entries. This proves (2).

## Comparing ranks over the two fields

Write $`g_1,\ldots,g_u`$ for the combined list, reusing $u$ for its length. Fix for each $y\in C$ a vector $`v_y\in\{-1,0,1\}^u`$ with $`y=v_y\cdot g`$ and take $`v_0=0`$. Encode each possible test in (1) by the polynomial row

~~~math
                    \left(P_0,\ \sum_i P_i v_{y_i}\right).
~~~

There are finitely many different rows. Each entry has one-norm at most $m^3$ and degree at most $(\ln m)^2$. All ranks of systems of these rows are the same at $\alpha$ and at $x$ modulo $p$. Indeed a minor $G$ of size $a\le u+1$ has degree at most $a(\ln m)^2$ and one-norm at most $a!m^{3a}$. Vanishing at $\alpha$ implies vanishing at $x$ by monic division. In the other direction, if $G(\alpha)\ne0$ then

~~~math
      \ln|N_{\mathbb Q(\alpha)/\mathbb Q}G(\alpha)|
          \le d\ln(a!m^{3a})+a(\ln m)^2 H .                               \tag{3}
~~~

By (2) the right side is $O(m(\ln m)^3(\ln\ln m)^2)=o(\ln p)$. Since $F$ is monic the norm is a nonzero integer, which would be divisible by $p$ if $G(x)=0$. This proves rank preservation.

Take the system of rows that vanish on $(1,g)$ at $x$. Its row space excludes the first coordinate vector, and also excludes every test row whose evaluation on that vector of generators is nonzero. By the rank comparison the corresponding exclusions hold at $\alpha$. Thus the common nullspace over $\mathbb Q(\alpha)$ has a point with nonzero first coordinate on which none of the excluded rows vanishes. This uses that a vector space over an infinite field is not a finite union of proper subspaces. Normalize the point to $(1,g')$ and set $`f(y)=v_y\cdot g'`$. This gives both implications of (1), including injectivity by testing differences.

## The integer cutoff for the degree

Suppose for some fixed $c>0$ that a single word of $d-1$ affine instructions with arbitrary additive constants admits at least $e^{cm}$ starts in $C$. Then simultaneously for all integers $2\le t\le m^3/2$,

~~~math
           \boxed{\displaystyle
             |tC|\ \ge\ (1-e^{-\sqrt m})\,t^d k .}                    \tag{4}
~~~

In particular if $K\le M$ with $M$ an integer at most $2m$, then $`d\le\lfloor\log_2 M\rfloor`$ eventually. Indeed if $2^d>M$ then $2^d\ge M+1$ and $(1-e^{-\sqrt m})(M+1)>M$. The same conclusion holds if $K\le M+1/2$. For a larger range of $K$ and $t$ with a different error see [the local box estimate](the-degree-forces-growth-of-every-repeated-sumset.md#statement).

Work with $A=f(C)$ in the additive group of $\mathbb Q(\alpha)$. We still have $`|A+A|=Kk`$. The same convex progression theorem covers $A$ by $e^{O(r)}$ translates of $B'=\psi(Q'\cap\mathbb Z^a)$, now with $a=O(r)$, $`|B'|\le k e^{O(r)}`$ and no finite subgroup. Put $L=\lceil e^{2\sqrt m}\rceil$. Partition $Q'$ into at most $(4L+1)^a$ parts such that differences in each part belong to $Q'/L$. For example, cover by translates of $Q'/(2L)$ using a maximal packing of translates of $Q'/(4L)$ and assign each point to the first covering translate.

Label each element of $A$ by a covering translate and the part of a chosen preimage in $Q'$. The first $d$ states can have at most $\exp(O(dr\sqrt m))=\exp(o(m))$ such label sequences. Two distinct starts have the same sequence. The successive differences between the two paths obey multiplication by $x$, an equality of differences preserved by (1) regardless of the instructions. Their nonzero initial difference $w$ gives state differences

~~~math
           w_j=\alpha^j w=\psi(u_j),\qquad
              u_j\in (Q'/L)\cap\mathbb Z^a,\quad 0\le j\lt d .
~~~

The $`w_j`$ are a rational basis of $\mathbb Q(\alpha)$ since $w\ne0$. Project along each rational line $`\mathbb Q w_j`$ by deleting coordinate $j$ in this basis. The number of lines meeting $A$ is at most

~~~math
            \frac{k e^{O(r)}}{L+1}.                                  \tag{5}
~~~

Indeed from one point on each line add $`0,w_j,\ldots,Lw_j`$. The resulting points are all distinct. They lie in the same covering translates enlarged from $Q'$ to $2Q'$. The image of the enlarged progression has size at most $`5^a |B'|`$ by the packing argument used for (2).

For clarity we give the discrete compression argument. Clear denominators in this basis. On each line parallel to one axis replace the occupied coordinates by the initial interval of nonnegative integers of the same size. The size of the $t$-fold sum cannot increase. In each projected output fiber the new count is the largest sum of $t$ nonempty input fiber sizes less $t-1$, which is a lower bound on the old count by the sum inequality in $\mathbb Z$. No other coordinate projection grows, since each relevant union of sets of coordinates becomes an initial interval with length the maximum of the old lengths. Compressing each axis in turn produces a downset. Indeed nesting along an earlier axis is preserved because nested fibers have ordered sizes.

The number of points of the downset with every coordinate positive is at least $k-dk e^{O(r)}/(L+1)$ by (5). For every such point $a$, the whole box $`ta-\{0,\ldots,t-1\}^d`$ belongs to the $t$-fold sum by decreasing individual coordinates of the summands. These boxes are disjoint for distinct $a$. We obtain (4) by (1).

## A return estimate without a finite length error

Suppose $C=-C$ and let $P$ be the probability of staying in $C$ through $m$ affine steps with independent differences of fair bits, from a uniform starting vertex. Let $`h_2(\alpha)`$ be the limit of the collision entropy of ordinary binary sums at $\alpha$ divided by length. It exists by subadditivity, since collision on successive blocks implies collision on the whole word. Then

~~~math
                         -\ln P\ge m h_2(\alpha)-10\ln K.              \tag{6}
~~~

Indeed $A=-A$ and the labeled paths in $A$ have the same probability by (1). The [path joining inequality (5)](joining-paths-and-recovering-the-abel-limit-at-any-decay-speed.md#an-upper-bound-on-short-survival-from-one-longer-collision-count) holds there for every repetition count $q$. Its proof uses only finite sums, convolution and the fact that a positive definite function has its maximum at zero. On this additive group the latter follows from the two-by-two positive semidefinite matrix. Alternatively all the finitely supported functions in the proof are sums or products of autocorrelations with nonnegative coefficients, where convolution and multiplication preserve positive definiteness. The first application to the constant one includes a multiplication by a finitely supported weight. For the Fourier proof one can restrict at each finite step to the finitely generated free abelian group containing the supports, and use its character torus. Dilation is an automorphism of $\mathbb Q(\alpha)$ since $\alpha\ne0$ in the path setting.

Consequently with $`R_{qm}`$ the native collision entropy we have $`(kP)^q\le k^{q+1} K^{10q}e^{-R_{qm}}`$ as in [the finite walk bound (6)](one-orbit-intersection-versus-one-repeated-sumset.md#a-single-length-using-just-doubling-and-random-paths). Let $q$ tend to infinity.

## Lifting long powers on one translate

Fix the cover by translates of $B$ used in (2). There is a choice of the map in (1) that also preserves, in both directions, all relations

~~~math
         z-z'=x^j(y-y'),\qquad
       z,z'\in C,\quad y,y'\in C,\quad y-y'\in B-B,\quad 0\le j\le m .                  \tag{7}
~~~

In particular the same map works whenever both sources belong to one translate of $B$, simultaneously for all translates. This deals with high powers of $x$, for which simply multiplying the degree allowance in (3) by the matrix size would cost too much.

For the proof enlarge the list of elements to include
$`B_*=\phi((2a+2)Q\cap\mathbb Z^a)`$. These elements still require only $O(m)$ extra generators with coefficients in $`\{-1,0,1\}`$. Indeed if a maximal dissociated subset has size $v>0$, packing as for (2) gives

~~~math
                 2^v\le (2(2a+2)v+1)^a |B|.
~~~

Include all true additive rows $`v_b+v_c-v_e`$ for $b+c=e$ on the enlarged list, and all true difference equalities there. Write $W$ for their rational row span, with zero in the initial constant column. We claim that the vectors $`(0,v_y-v_{y'})`$ for $y,y'\in C$ with $y-y'\in B-B$ together span at most $a$ dimensions modulo $W$.

Choose independent lattice points $`u_1,\ldots,u_h`$ in $Q$ spanning $Q\cap\mathbb Z^a$ over the rationals, so $h\le a$. The choice maximizing their parallelepiped volume in that span ensures that every lattice point $u\in Q$ is $`\sum c_i u_i`$ with rational $`|c_i|\le1`$, by replacing one column at a time. Use any common positive denominator $`D_0`$. For integer $`0\le t\le D_0`$ the residuals

~~~math
                   v(t)=tu-\sum_i\lfloor tc_i\rfloor u_i
~~~

are lattice points in $hQ$ and vanish at both ends. Each step adds $u$ and at most one signed copy of each $`u_i`$. Even the intermediate points lie in $(2a+2)Q$. Therefore the additive rows, applied after $\phi$ and summed over these steps, express the vector of $\phi(u)$ modulo $W$ as the combination with coefficients $`c_i`$ of the vectors of $`\phi(u_i)`$. This holds also for $h=0$ since then $`B=\{0\}`$. All the indicated differences agree with differences inside $B$ by the included rows. This proves the claim.

Include a rational basis chosen from the constant rows spanning $W$ in the system. Compare ranks only for systems containing these basis rows, using minors that include all of them. The basis remains independent modulo $p$ by the previous minor bound. Add the rows for (1) and (7) which are true modulo $p$, and if desired one further row to test an exclusion. In each such minor expand the determinant by multilinearity in the rows from (7). Every term taking the high-power part of more than $a$ rows vanishes identically by the claim, since the basis rows are present. Thus the degree of a minor of size $b'$ is at most

~~~math
                       b'(\ln m)^2+am .
~~~

The coefficient one-norm estimate of (3) is unchanged with $b'$ in place of the size there. The extra $amH$ in the norm bound is still $o(\ln p)$. These minors suffice for all needed rank tests, since independent basis rows can be extended to a row basis in either field. The same normalized nullspace construction proves (7).
