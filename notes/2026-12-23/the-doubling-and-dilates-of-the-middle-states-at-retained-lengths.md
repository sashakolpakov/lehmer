# The doubling and dilates of the middle states at retained lengths

## The expansion of every subset

Take $n=2^j$, $`h=\lceil\log_2 j\rceil`$, an $n$-bit prime and $x$ of order at least $n$. Write

~~~math
 A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad S=\ln |A|,\quad s=S/n,\qquad
 D=(A-A)\cap x^{-n}(A-A).
~~~

Use the [retained lengths](doubling-near-the-smallest-ordinary-binary-count.md#a-question-with-integer-comparisons). In detail, let $`C_j`$ be the minimum of $`|A|`$ over the indicated inputs, $`s_j=2^{-j}\ln C_j`$, and require

~~~math
   i^3s_i\ge j^3s_j\quad (j\lt i\le2j),\qquad
   |A|^{jh}\le C_j^{jh+1},\qquad s_j\longrightarrow0 .
~~~

Use the [unit lift and estimates (1)](an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds) with degree $d$, log Mahler measure $H$ and

~~~math
         X=S-nH,\qquad r=\ln(1/s),\qquad W=Xs^{1/3}/r.
~~~

Here $X>0$, $X\ll ns/j$, $H\sim s$, $d\ll W$ and $d\ln n=o(n)$. The argument works also with the integer-length version of those estimates.

For each fixed positive integer $q$ let $q\cdot D$ denote scalar multiplication and $qD$ the sum of $q$ copies. Uniformly over the inputs,

~~~math
 \boxed{\begin{aligned}
   \min_{\varnothing\ne B\subseteq D}
          \ln\frac{|B+q\cdot D|}{|B|}
           &=d\ln(1+q)+o(W),
   \\ \ln\frac{|D+q\cdot D|}{|D|}
           &=d\ln(1+q)+o(W),
   \\ \ln\frac{|qD|}{|D|}&=d\ln q+o(W).
 \end{aligned}}                                                       \tag{1}
~~~

For independent additions there is a law of almost full entropy on $D$ with gain at most $d(\ln2)/2+o(W)$, proved in (11) below.

Thus the [single addition and subset tests](a-finite-list-of-tests-for-the-middle-state-at-every-prime.md#expansion-against-every-subset) have the expansion of a full lattice region up to this precision. The error is $o(d)$ if $W=O(d)$. The result concerns the indicated near-minimizers. It does not give the upper bound on a positive weight of arbitrary inputs required by those tests.

## The two adjacent blocks

Work at the lifted unit with minimal polynomial $P$. Indeed a difference of two bounded-digit words on $2n$ places has absolute norm at most $`e^{2nH}(O_q(n))^d`$ if nonzero. This is less than the prime, so equality of all readings here, including equality across the two blocks, lifts exactly.

Use the [stable multiple and final block](an-upper-bound-on-doubling-at-the-retained-lengths.md#the-final-block-and-projection) $Q$ of $P$. Put $k=\deg Q$, $a=k-d$, and let $T$ be multiplication by the variable in the power basis modulo $Q$. It is integral unimodular. Reduction modulo $P$ on lattice points is denoted by $\pi$, with kernel $\Lambda$ of rank $a$ preserved by $T$ and $T^{-1}$. Use $`v_i=T^i v_0`$ with $`v_0`$ the first basis vector. Put

~~~math
  Z_m=\sum_{i=0}^{m-1}[-1/2,1/2]v_i,\qquad
  Z=Z_n,\quad R=T^n,\quad Y=Z+RZ,\quad K=Z\cap R^{-1}Z .
~~~

Write $`|\ |`$ for volume on bodies and cardinality on finite sets. The estimates we use are

~~~math
       k=O(W),\qquad a=O(W/r),\qquad
       \ln|Z|=O(ns),\qquad
       \max_{0\le i<2n} v_i^{\mathsf T}G^{-1}v_i=O(s),
       \quad G=\sum_{i=0}^{2n-1}v_i v_i^{\mathsf T}.                  \tag{2}
~~~

For the volume estimate, the log covolume of the fitting shifts of $Q$ at the construction width $`m<n/2`$ is at most $mH+O(X)$ by [(5) and the orthogonal sums](an-upper-bound-on-doubling-at-the-retained-lengths.md#choosing-the-multiple-at-a-width-controlled-by-the-excess). Each further shift costs at most $2H$ by the successive ratio there and monotonicity of the orthogonal distance under adding preceding shifts. Complementary minors and Cauchy–Binet add at most $\tfrac12\ln\binom nk\ll k\ln(\mathrm e n/k)\ll ns$ for the log volume, since $k\ll ns^{4/3}/(jr)$. For the last estimate in (2) keep just an interval of $m+1$ columns with $`v_i`$ at an endpoint. Its leverage there is at most $1-e^{-4H}$ by the same determinant ratio, deleting that endpoint.

For a body $U$ write $`L(U)=|\Lambda\cap U|`$. Our scale for a single binary fiber is

~~~math
                      V=|K|\frac{L(Y)}{L(Z)^2}.
~~~

For $z$ in the lifted ring let $`B_z`$ consist of second coordinates $v\in A$ with $z-\beta^n v\in A$, where $\beta$ is the unit. We will prove

~~~math
          \ln\max_z|B_z|=\ln V+o(W),\qquad
          \ln|D|=\ln V+d\ln2+o(W).                                  \tag{3}
~~~

In particular taking differences of just one fiber recovers the log size of the whole signed intersection to within $o(W)$.

## A fundamental cell near the cut

Set $\eta=1/r$. For every fixed $c>0$ and centered symmetric convex body $U$ in the ambient space, a translate of $cU$ contains at most $`L(U)\exp(O_c(a))`$ lattice points of $\Lambda$, and

~~~math
                \ln L(\eta U)\ge\ln L(U)-O(a\ln(2r)).
~~~

For the first assertion split points according to their classes modulo $b\Lambda$ with $b\ge 2c$ integral. Subtract one point per class and divide by $b$. The second follows in the same way with $b=\lceil 2r\rceil$. In particular both log errors are $o(W)$.

There is a centered fundamental parallelepiped $F$ of $\mathbb Z^k$ on $k$ consecutive columns, covered by $\exp(o(W))$ translates of $\eta K$. To prove this, put $l=\lceil k r^{10}\rceil=o(n)$ and choose the columns in the first $l$ places. The [volume derivative argument (5)](near-full-volume-for-binary-readings-of-a-stable-recurrence.md#filling-the-volume-in-logarithmic-size) gives a choice with

~~~math
          \ln |Z+2rF|-\ln|Z|\le 4r k^2/l=o(W).
~~~

Indeed the log volume derivatives in the $n$ segment lengths are nonnegative and sum to $k$, and each site occurs in a random such block with probability at most $2k/l$. Log volume is concave along a Minkowski addition ray.

On the other side use disjoint successive steps of length $l$ from $\lceil n/2\rceil$ through $n$. By (2) and $`|Z_{\lceil n/2\rceil}|\ge1`$ some step starting at $b$ has

~~~math
            \ln |Z_{b+l}|-\ln |Z_b|\ll ls.
~~~

Then $`U=T^{-b}Z_b\subseteq R^{-1}Z`$ and $`U+F\subseteq T^{-b}Z_{b+l}`$. Concavity gives $`\ln |U+2r F|-\ln|U|\ll rls=o(W)`$. For either $U$ or $Z$, pack disjoint translates of $\eta U/2$ or $\eta Z/2$ centered on $F$ until maximal. The volume bounds give $\exp(o(W))$ translates, hence a cover by translates of $\eta U$ or $\eta Z$. Use $4r$ instead of $2r$ to halve both covering radii. Each nonempty intersection of two covering pieces is contained in a translate of $\eta K$ by subtracting a point of the intersection. This proves the claim. In fact the same cell can be covered by $\exp(o(W))$ translates of $r^{-7}K$. Replace $4r$ by $4r^7$ in the volume estimates for this same block. The two costs are $O(r^7 k^2/l+ r^7ls)=o(W)$ since $r^{17}s=o(1)$. In particular all multiples of $F$ up to $O(r)$ admit such a cover at radius $O(r^{-6})$.

## Counting all slices from above

Consider the lattice points $v$ modulo $\Lambda$ that admit a lift with

~~~math
          v\in c_1+tZ,\qquad Rv\in c_2+tZ+\Lambda
~~~

for any real centers $`c_1,c_2`$ and fixed $t>0$. Even after adding the image of all lattice points in any fixed multiple of $F$, their number is at most

~~~math
                         t^k V\exp(o(W)).                            \tag{4}
~~~

To see this, choose a witness for each resulting class, recording a pair $(v,\lambda)$ with $v$ integral and $\lambda\in\Lambda$. Thus $v$ and $Rv-\lambda$ belong to the indicated translates of $tZ$ enlarged by fixed multiples of $F$ and $RF$, respectively. Replace the pair by

~~~math
                     (v+u,\lambda+Ru-w)
           \qquad(u,w\in\eta Z\cap\Lambda).
~~~

This gives $L(\eta Z)^2$ different witnesses for the same class, with $t$ enlarged to $t+\eta$. Over each lattice point $v$ place the cell $v+F$, disjoint up to boundaries for each fixed $\lambda$. This only increases the fixed multiples of $F,RF$. By the cell cover, the enlarged constraints are a union of at most $\exp(o(W))$ pairs of translates of $(t+O(\eta))Z$, since $K\subseteq Z$ and $RK\subseteq Z$.

For each such pair the possible $\lambda$ lie in a translate of $(t+O(\eta))Y$, giving at most $L(Y)\exp(o(W))$ choices. For each choice the allowed real $v$ have volume at most $`(t+O(\eta))^k|K|`$ by Brunn–Minkowski. Indeed half the difference set is contained in $(t+O(\eta))K$. Divide by $L(\eta Z)^2$ to obtain (4).

Use the basis of the lifted ring from the first $d$ columns of $F$, which are consecutive powers of the unit. Write $`E_q=\{0,\ldots,q\}^d`$ in this basis. It lifts inside $2qF$. In particular (4) yields

~~~math
      |B_z+E_q|\le V e^{o(W)},\qquad
      |qD+E_q|\le(2q)^k V e^{o(W)}.                                 \tag{5}
~~~

The two tests use respectively binary readings with their actual centers and signed readings with center zero.

## Rounding a neighborhood of the central slice

Take independent uniform $w\in\eta Y$ and $t\in(1-3\eta)K$. Choose a measurable decomposition $`w=u_w+Rv_w`$ with $`u_w,v_w\in\eta Z`$, for example by a finite choice of active constraints for vertices of the feasible polytope. Put $`c=\tfrac12\sum_{i<n}v_i`$, where the sum starts at zero. Use targets

~~~math
            U=c+u_w-Rt,\qquad V_0=c+v_w+t .
~~~

Both belong to $c+(1-2\eta)Z$. The joint differential entropy is

~~~math
       \mathsf h(U,V_0)=\ln|\eta Y|+\ln|K|+k\ln(1-3\eta).
~~~

Indeed $`(U,V_0)\mapsto(w,V_0)`$ is an affine map of determinant one, and conditionally on $w$ the second coordinate is a translate of $t$.

Round the two targets independently given the targets, to binary readings $U',V'$ modulo $Q$, using the [conditional entropy estimates](an-upper-bound-on-doubling-at-the-retained-lengths.md#entropy-on-the-quotient) before reduction modulo $P$. For clarity the estimates used for either target $L$ with output $L'$ are

~~~math
 \begin{aligned}
  \mathsf H(L'\mid L)&\ge \tfrac12\ln\det(2\pi\mathrm e\Sigma)-O(W/r),
  \\ \mathbb E\|\Sigma^{-1/2}(L'-L)\|^2&\le k+O(k/r),
 \end{aligned}
~~~

where $\Sigma$ is $\eta(1-\eta)$ times the Gram matrix of the final block of columns. These follow there uniformly in the prescribed target, so apply to the present joint law. The Gaussian maximum entropy bound therefore gives $\mathsf h(L-L')\le\tfrac12\ln\det(2\pi\mathrm e\Sigma)+O(k/r)$. The errors have densities since the targets have densities and outputs are finite. Apply mutual information to the pair, using the sum of these last two differential entropy bounds for the conditional entropy of the targets given the outputs. This gives

~~~math
           \mathsf H(U',V')\ge \ln|\eta Y|+\ln|K|-o(W).
~~~

A projected reading fixes its lift in $c+Z$ up to at most $L(2Z)$ choices, so

~~~math
    \mathsf H(\pi U',\pi V')\ge
             \ln|\eta Y|+\ln|K|-2\ln L(Z)-o(W).                     \tag{6}
~~~

We next prove

~~~math
   \mathsf H(\pi(U'+RV'))\le\ln|\eta Y|-\ln L(Y)+o(W).              \tag{7}
~~~

The important point is to keep the volume of $\eta Y$ with leading constant one in both estimates.

### The volume after the rounding error

Let $\mathbb B$ be the unit Euclidean ball in $k$ dimensions. For $b\ge0$ we have

~~~math
      \ln\frac{|Y+b\sqrt{k}\,G^{1/2}\mathbb B|}{|Y|}
                         \ll k(b\sqrt s)^{2/3}.                     \tag{8}
~~~

In coordinates multiplied by $G^{-1/2}$ the generators $`u_i`$ satisfy $`\sum_i u_i u_i^{\mathsf T}=I`$ and $`\|u_i\|^2\le C s`$ by (2). Write $`M_l`$ for the sum of the $l$-dimensional parallelepiped volumes of all $l$-tuples of different generators, counted once per subset, with $`M_0=1`$. The volume after adding a ball of radius $\rho$ in these coordinates is

~~~math
                  \sum_{l=0}^k M_{k-l}\kappa_l\rho^l ,
~~~

where $`\kappa_l`$ is the unit ball volume in dimension $l$. This follows by adding the segments one by one. Each contributes its length times the volume of the projection of the preceding body on its orthogonal hyperplane, giving the formula by induction.

Fix any independent $k-l$ generators and project the others to their orthogonal complement. The squared $l$-volumes sum to one by Cauchy–Binet, and each volume is at most $(Cs)^{l/2}$. Hence their sum is at least $(Cs)^{-l/2}$. Counting the extensions to a basis yields

~~~math
       M_{k-l}\le\binom kl (Cs)^{l/2} M_k .
~~~

With $\rho=b\sqrt k$ and $`\kappa_l\le(C'/\sqrt l)^l`$ for $l\ge1$, the volume ratio is bounded by

~~~math
        \sum_{l\ge0}\frac{(C'' b\sqrt s\,k^{3/2})^l}{(l!)^{3/2}}
                   \le\exp\big(O(k(b\sqrt s)^{2/3})\big).
~~~

For the last inequality use the sum of the $3/2$ powers bounded by the $3/2$ power of the sum. This proves (8).

Set $`E=(U'-U)+R(V'-V_0)`$ and $`J=\lceil\|G^{-1/2}E\|/\sqrt k\rceil`$. Since $G$ dominates both $\Sigma$ and $R\Sigma R^{\mathsf T}$, the second moment estimates give $\mathbb E J^2=O(1)$, and $\mathsf H(J)=O(1)$ by comparison with a geometric distribution. We have $W\to\infty$ since $H\to0$ for nontorsion units forces $d\to\infty$ by finiteness in bounded degree and bounded measure.

Given $J$, each possible projected sum has a representative in

~~~math
         c+Rc+\eta Y+J\sqrt k\,G^{1/2}\mathbb B .
~~~

Add all shifts in $\eta^2Y\cap\Lambda$ to one representative per class, then add disjoint fundamental cells $F$. Since $K\subseteq Y$, the cell argument with $\eta^2$ in place of $\eta$ covers $F$ by $e^{o(W)}$ translates of $\eta^2Y$ with the same initial length $l$. Thus the log count conditional on $J$ is at most

~~~math
 \begin{aligned}
     &\ln|(\eta+2\eta^2)Y+J\sqrt k\,G^{1/2}\mathbb B|
                                   -\ln L(\eta^2Y)+o(W)
     \\ &\hspace{12pt}\le \ln|\eta Y|-\ln L(Y)
                +O\big(k(J r\sqrt s)^{2/3}\big)+o(W).
 \end{aligned}
~~~

Here (8) applies after dividing by $\eta+2\eta^2$, and the lattice loss is $O(a\ln(2r))=o(W)$. Averaging and paying $\mathsf H(J)$ proves (7).

Subtract (7) from (6). Given the projected sum, the second coordinate determines the first, so the conditional entropy is at most $`\ln\max_z|B_z|`$. This proves the lower bound in the first part of (3). Its upper bound is (5).

## From one fiber to all subsets

We record a lattice argument. Suppose $L\subset\mathbb Z^d$ is finite nonempty with

~~~math
                      |L+E_1|\le |L|e^{o(W)},\qquad d=O(W).
~~~

For nonempty finite $B$ with $`|B|\le |L|`$ and each fixed integer $q\ge1$ such that $`|L+E_q|\le |L|e^{o(W)}`$, we claim

~~~math
       \ln\frac{|B+q\cdot L|}{|B|}\ge d\ln(1+q)-o(W)
                           \qquad\text{if } B\subseteq L.             \tag{9}
~~~

For $q=1$ no inclusion is needed. The same argument gives a lower bound $d\ln2-o(W)$ in that case when $`|B|\le |L|e^{o(W)}`$.

First compress a pair of sets $`B_0,L`$ along each coordinate, replacing fibers by initial intervals of nonnegative integers of their respective sizes. This preserves cardinalities and cannot increase the sumset, since a nonempty pair of integer fibers has sum size at least the sum of their sizes minus one, and the compressed sums in each output fiber are nested. Previously compressed coordinates remain compressed by nesting of the corresponding fibers. The resulting downsets $`B_0',L'`$ also satisfy $`|L'+E_1|\le |L+E_1|`$, since $`E_1`$ is unchanged by compression.

For $u\in L'$ let $z(u)$ count its zero coordinates. The downset property gives

~~~math
                   |L'+E_1|=\sum_{u\in L'} 2^{z(u)} .
~~~

Indeed subtract one from each positive coordinate of a point of $`L'+E_1`$, retaining zeros. At least half of $L'$ therefore has $o(W)$ zeros. The number of possible zero patterns of these points is $e^{o(W)}$ since $d=O(W)$ and $`\sum_{i\le b}\binom di\le (\mathrm e d/b)^b`$ for $1\le b\le d$. One pattern supplies $`|L|e^{-o(W)}`$ points. Let $I$ be its set of positive coordinates and $`m=|I|=d-o(W)`$. Subtract one on $I$ from these points and restrict to $I$ to obtain a set $`L_0`$ in $m$ coordinates. Then $`L_0+\{0,1\}^m`$, padded by zeros, is contained in $L'$.

On each nonempty fiber $C$ of $`B_0'`$ with coordinates outside $I$ fixed, Brunn–Minkowski applied after adding unit cubes gives

~~~math
   |C+L_0+\{0,1\}^m|\ge
                   (|C|^{1/m}+|L_0|^{1/m})^m.
~~~

The added pair of unit cubes is exactly covered by the indicated binary translates of a unit cube. If $m=0$ then $d=o(W)$ and the desired lower bounds are trivial. Otherwise summing over the fibers and using $`|C|\le |B_0|`$ gives

~~~math
           \frac{|B_0+L|}{|B_0|}
                \ge \left(1+(|L_0|/|B_0|)^{1/m}\right)^m .           \tag{10}
~~~

For $q=1$ take $`B_0=B`$. For $q>1$ split $B\subseteq L$ by residues modulo $q$ in every coordinate and take $`B_0`$ from one nonempty class by subtracting the residue and dividing by $q$. Adding $`E_{q-1}`$ to the original class gives $`q^d|B_0|`$ points in $`L+E_q`$. Hence $`|B_0|\le q^{-d}|L|e^{o(W)}`$. In (10) the logarithm is therefore at least $m\ln(1+q)-o(W)$ since $t\mapsto\ln(1+e^t)$ is $1$-Lipschitz. The class sums with $q\cdot L$ are disjoint, proving (9).

Choose a maximizing $`B_z`$. By (5) it satisfies the lattice hypothesis with $`L=B_z`$. Use (10) for $`B_0=-B_z`$. As $`B_z-B_z\subseteq D`$, this gives $`|D|\ge 2^d V e^{-o(W)}`$. The reverse bound follows from (5) and $k-d=o(W)$, proving (3). Now (5) with the first multiple of $D$ and any fixed grid $`E_q`$ gives $`|D+E_q|\le |D|e^{o(W)}`$ by (4). Apply (9) with $L=D$. Finally $D+q\cdot D\subseteq(q+1)D$ and (5) bounds the latter by $`(q+1)^d |D|e^{o(W)}`$. This proves (1).

The equality for $q=1$ places the minimum subset expansion at the same order and leading coefficient as ordinary doubling at these inputs whenever $W=O(d)$. To obtain uniform growth by a smaller upper bound one would still have to change the regime of lengths or exploit additional arithmetic.

## A law of almost full entropy

Write $`b=\ln|D|`$. There is one law on $D$ such that, for independent copies $`U_1,U_2,\ldots`$ and every fixed primitive integer vector $`(q_1,\ldots,q_l)`$,

~~~math
 \boxed{\begin{aligned}
      \mathsf H(U_1)&\ge b-O(W\ln r)=(1-o(1))b,
      \\ \mathsf H\left(\sum_i q_i U_i\right)-\mathsf H(U_1)
            &= \tfrac d2\ln\left(\sum_i q_i^2\right)+o(W).
 \end{aligned}}                                                       \tag{11}
~~~

Primitive means that the coefficients have gcd one. Divide any nonzero vector by its gcd before applying the formula, since multiplication by this fixed integer preserves entropy. For the first line, $`b\ge 2S-\ln|A+x^n A|`$ by taking differences in a largest fiber with one fixed point. The [volume bound (4)](a-common-orbit-in-the-two-block-overlap-at-every-prime.md#a-volume-estimate-in-the-original-prime-cycle) at $n$ gives $`\ln|A+x^n A|\le S+nH+o(X)`$ since the [gcd has log measure](an-upper-bound-on-doubling-at-the-retained-lengths.md#paying-for-the-initial-lift) $H$. Consequently $b\ge(1-o(1))X$ and $W\ln r=o(b)$.

### A metric and two lattices

Use the [Lewis coordinates](one-metric-for-all-alphabets-and-all-images.md#the-common-metric) for the columns of $Z$. Thus in some Euclidean norm on $\mathbb R^k$ the generators are $`w_i e_i`$ with $`w_i>0`$, $`\|e_i\|=1`$ and $`\sum_i w_i e_i e_i^{\mathsf T}=I`$. In these orthonormal coordinates $Z\subseteq (\sqrt k/2)\mathbb B$. Moreover

~~~math
               \ln\frac{|Z+t\sqrt k\,\mathbb B|}{|Z|}
                                         \ll k t^{2/3}.             \tag{12}
~~~

In the proof of (8) the sum of the projected $l$-volumes for the remaining generators is now at least one. Indeed Cauchy–Binet for the projected unit directions with weights $`w_i`$ gives one for the sum of the squared volumes weighted by products of the $`w_i`$. Replacing the squares by absolute volumes only increases it, since the projected directions have norm at most one. This gives (12) by the same calculation. In particular a ball of radius $t\sqrt k$ can be covered by $\exp(O(k(t/\eta)^{2/3}))$ translates of $\eta Z$ by packing disjoint translates of $\eta Z/2$.

On pairs take the orthogonal sum of this norm with itself and put

~~~math
       \Gamma=\{(u,v)\in\mathbb Z^{2k}: Ru-v\in\Lambda\},
              \qquad L=\Lambda\times\Lambda .
~~~

Then $\Gamma$ has rank $k+a=d+2a$, $L$ has rank $2a$, and $\Gamma/L$ identifies with the lifted ring by sending a pair to $\pi u$. Each $x\in D$ has a representative in $2Z\times 2Z$. For $z$ in the span of $\Gamma$ define

~~~math
    c_z(x)=\min_{u\in x}\|u-z\|^2,
         \qquad A_{t,z}=\sum_{x\in\Gamma/L}e^{-c_z(x)/(2t^2)}
         \quad(t>0).
~~~

Here $u\in x$ means a representative pair. Write $\sigma=r^{-3}$. For $t\ge\sigma$,

~~~math
      \ln A_{t,z}-\ln A_{\sigma,0}
                   \le (d+2a)\ln(t/\sigma)+o(W),                     \tag{13}
~~~

uniformly in $z,t$. To prove this, write $`\Theta_M(t,z)`$ for the sum of $`e^{-\|u-z\|^2/(2t^2)}`$ over a lattice $M$ and omit $z$ at zero. Pairing opposite shifts in $L$ about each minimizing representative gives

~~~math
          A_{t,z}\Theta_L(t)\le\Theta_\Gamma(t,z).
~~~

In the other direction a shortest representative $u$ satisfies $`\|u+v\|\ge\|u\|`$ and $`\|u+v\|\ge\|v\|/2`$ for $v\in L$. Hence

~~~math
     \Theta_\Gamma(\sigma/\sqrt{1+\eta})
                \le A_{\sigma,0}\Theta_L(2\sigma/\sqrt\eta).
~~~

By Poisson summation on its span, $`\Theta_M(t,z)\le\Theta_M(t)`$ and $`t^{-\mathrm{rank}(M)}\Theta_M(t)`$ is nonincreasing. The first follows by bounding the dual phases by one, the second by monotonicity of each dual Gaussian. Applying these to the two displays costs at most $O(k\eta+a\ln(2r))=o(W)$ beyond the displayed main term of (13).

### Smoothing and conditioning

On $\Gamma/L$ take a random variable $N$ with probabilities proportional to $`e^{-c_0(x)/(2\sigma^2)}`$. We have

~~~math
          \ln A_{\sigma,0}\ge b-O(k\ln r).                          \tag{14}
~~~

Indeed representatives of $D$ lie in a ball of radius $\sqrt{2k}$ in the span of $\Gamma$. Cover this ball by $\exp(O(k\ln r))$ balls of radius $\sigma\sqrt k$ by ordinary Euclidean packing. Differences from one fixed point in the most populated ball give distinct classes of cost at most $4\sigma^2 k$, proving (14).

Let $`X_0`$ be uniform on $D$ independently of $N$. Then

~~~math
                         \mathsf H(X_0+N)\le b+o(W).                \tag{15}
~~~

To see this let $`J=\lceil\sqrt{c_0(N)}/(\sigma\sqrt k)\rceil`$. The exponential moment $`\mathbb E\exp(c_0(N)/(4\sigma^2))`$ equals $`A_{\sqrt2\sigma,0}/A_{\sigma,0}`$. By the explicit error in (13) its logarithm is $O(k+a\ln r)=O(W)$. Thus $\mathbb E J^2=O(1+W/k)$ and $\mathsf H(J)=O(1+W/k)=o(W)$ by comparison with a geometric distribution, since $k\ge d\to\infty$.

Given $J$, a representative pair for the sum lies in the product of two copies of $`2Z+J\sigma\sqrt k\,\mathbb B`$. By (12) cover the two noise balls by translates of $\eta Z$ at a total log cost $O(k(J\sigma/\eta)^{2/3})$. On each pair of resulting translates apply (4) with $t=2+\eta$, whose proof is uniform for $2\le t\le3$. By (3) the conditional log count is at most

~~~math
                   b+O(k(J\sigma/\eta)^{2/3})+o(W).
~~~

The average of the middle term is $O(k^{2/3} W^{1/3}(\sigma/\eta)^{2/3})=o(W)$. This proves (15).

Now the mean relative entropy of the conditional law of $N$ given $`X_0+N=y`$ with respect to its original law is $`\mathsf H(X_0+N)-b=o(W)`$. Fix an output $y$ of positive probability where this relative entropy is $o(W)$, with the additional property proved below, and take $`V_1,V_2,\ldots`$ independent with this conditional law. Put $`U_i=y-V_i`$. These are independent and supported on $D$, and

~~~math
       \mathsf H(U_1)=\mathsf H(V_1)
          =\ln A_{\sigma,0}+\frac{\mathbb E c_0(V_1)}{2\sigma^2}-o(W).
~~~

Together with (14) this gives the first inequality in (11).

Choose shortest representatives $`v_i`$ of $`V_i`$ by a fixed rule. For $`t=\sigma\sqrt{\sum q_i^2}`$ and $`z=\sum_i q_i\mathbb E v_i`$ the entropy bound against the weights defining $`A_{t,z}`$ gives

~~~math
 \begin{aligned}
   \mathsf H\left(\sum_i q_i V_i\right)
       &\le \ln A_{t,z}+\frac{\mathbb E\|\sum_i q_i v_i-z\|^2}{2t^2}
       \\ &\le \ln A_{t,z}+\frac{\mathbb E c_0(V_1)}{2\sigma^2}.
 \end{aligned}
~~~

The second line uses independence and centering. Subtract the previous entropy identity and use (13), with $a=o(W)$ and the coefficients fixed. Reflection and translation preserve entropy, proving the upper bound in (11).

### Simultaneous control of integer rounding

Use the same power basis as in (5), let $m=\lfloor r\rfloor$, and take $`J_0`$ independent uniform on $`\{-m,\ldots,m\}^d`$. We show that the output $y$ can be chosen with

~~~math
             \mathsf H(U_1+J_0)-\mathsf H(U_1)=o(W).                \tag{16}
~~~

First $`\mathsf H(X_0+J_0)\le b+o(W)`$. Indeed $`J_0`$ lifts into $2mF$, to which the stronger cell cover applies, so (4) and (3) give this bound. Also

~~~math
                \mathsf H(N-J_0)\le \mathsf H(N)+o(W).
~~~

To verify it, partition the possible lifts $u$ of $`J_0`$ in $2mF$ by the cover with translates of $O(r^{-6})K$, breaking ties arbitrarily. This costs $o(W)$ in entropy. The lift to $\Gamma$ is $(u,Ru)$, so within each piece the norm diameter of the lifted pairs is $`O(\sqrt k\,r^{-6})`$ in the metric of (12). Given the piece, write $v$ for a shortest representative of $N$ and $w$ for the indicated lift of $`J_0`$. Use the shifted weights in (13) at $t=\sigma$ and $z=-\mathbb E w$ with expectation in this piece. By independence,

~~~math
     \mathbb E\|v-w-z\|^2
                \le \mathbb E c_0(N)+O(kr^{-12}).
~~~

The entropy bound against these weights therefore costs $o(W)+O(kr^{-12}/\sigma^2)=o(W)$ above $`\mathsf H(N)=\ln A_{\sigma,0}+\mathbb E c_0(N)/(2\sigma^2)`$. This proves the assertion.

Writing $`Y_0=X_0+N`$ and using that $`(X_0+J_0,N-J_0)`$ determines $`Y_0`$, we get

~~~math
 \begin{aligned}
  &\mathsf H(X_0+J_0\mid Y_0)-\mathsf H(X_0\mid Y_0)
  \\ &\hspace{12pt}\le \mathsf H(X_0+J_0)-b+\mathsf H(N-J_0)-\mathsf H(N)
              \le o(W).
 \end{aligned}
~~~

Each conditional gain is nonnegative since $`J_0`$ is independent of $`(X_0,Y_0)`$. Adding this gain to the nonnegative relative entropy used to select $y$ gives mean $o(W)$, so a single $y$ has both properties. This proves (16).

For any independent integer vector $`J_1`$ supported on $[-C,C]^d$ for fixed $C$, take $`J_0`$ independent of everything else. Then

~~~math
  \mathsf H(U_1+J_1)
     \le \mathsf H(U_1+J_0)+\mathsf H(J_1-J_0)-\mathsf H(J_0)
     \le \mathsf H(U_1)+o(W).
~~~

The first two sums on the right determine $`U_1+J_1`$ and retain at least $`\mathsf H(J_0)`$ entropy given that sum, by conditioning further on $`U_1,J_1`$. The excess in the second term over $`\mathsf H(J_0)`$ is at most $d\ln(1+2C/(2m+1))=o(W)$.

### The lower bound from continuous entropy

Take independent continuous uniforms $`F_i`$ on the half-open unit cube in these $d$ coordinates, independent of the $`U_i`$. The [continuous entropy power inequality with cube smoothing](../2026-12-17/a-shannon-entropy-surplus-for-many-separated-power-bases.md) gives

~~~math
   \mathsf h\left(\sum_i q_i(U_i+F_i)\right)
            \ge \mathsf H(U_1)+\tfrac d2\ln\left(\sum_i q_i^2\right)
~~~

since each $`U_i+F_i`$ has differential entropy $`\mathsf H(U_i)`$. The left side is at most the entropy of its integer part by conditioning on that part. This integer part is $`\sum_i q_i U_i+J_1`$, with $`J_1=\lfloor\sum_i q_i F_i\rfloor`$ coordinatewise, independent and bounded as above. Take fixed integers $`a_i`$ with $`\sum_i a_i q_i=1`$. By data processing, the gain from adding $`J_1`$ to the sum is

~~~math
 \begin{aligned}
    \mathsf I\left(J_1;\sum_i q_i U_i+J_1\right)
         &\le \mathsf I\left(J_1;(U_i+a_iJ_1)_i\right)
         \\ &\le \sum_i \big(\mathsf H(U_i+a_i J_1)-\mathsf H(U_i)\big)
          =o(W).
 \end{aligned}
~~~

The second line uses independence given $`J_1`$ and the preceding bound for each fixed multiple of $`J_1`$. This proves (11). Reduction preserves the entropy of the output as well, by the bounded-digit norm estimate at the start.

For two independent copies the gain is $d(\ln2)/2+o(W)$. This is half the leading term for support expansion in (1). Neither estimate proves a uniform positive rate.
