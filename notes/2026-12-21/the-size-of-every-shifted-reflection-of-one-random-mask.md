# The size of every shifted reflection of one random mask

Let $p$ be a prime of bit length at least $n$, and $`x\in\mathbb F_p^\times`$ of order at least $n$. Write $s$ for the log number of binary sums on its first $n$ powers divided by $n$, $`h_n`$ for the least positive log measure of a nontorsion algebraic unit through degree $n$, and $\lambda=\ln p$. Assume

~~~math
                           s\to0,\qquad s/h_n\to1 .
~~~

The results apply in particular at all original minimizing pairs on the regular dyadic indices under failure of uniform growth, as in the [ideal quotient theorem](one-random-set-of-powers-for-all-ideal-quotients.md#at-a-single-prime).

Put independent uniform marks on all nonnegative integers and retain a position when its mark is at most $q$. Use the **same marks** at all widths, shifts and densities. Take independent fair bits $`\epsilon_j`$ on the retained positions and set all other bits to zero. Write

~~~math
             U_m=\sum_{0\le j\lt m}\epsilon_j x^j,\qquad
             V_m=\sum_{0\le j\lt m}\epsilon_j x^{-j}.
~~~

Use the laws conditional on the marks. Write $`H_*`$ for any Rényi entropy from negative log maximum mass through log support, including Shannon entropy.

## The scalar projection formula

With probability tending to one, uniformly over $m\ge n$, $s/\ln 2\le q\le1$, both signs and all integers $`|a|\le m`$,

~~~math
 \boxed{\displaystyle
    H_*(U_m\pm x^{m-1+a}V_m)
       =(1+o(1))\min\left\{\frac{m+|a|}{2}s,\lambda\right\}.}        \tag{1}
~~~

For example, take $m=\lfloor\lambda/s\rfloor$. The unprojected pair and either single coordinate have entropy $(1+o(1))\lambda$. Yet the scalar projections in (1) have entropy increasing from half that much to the full amount as $`|a|`$ runs from zero to $m$.

Changing the coefficient of the reflection also gives a restriction. Simultaneously at this $m$, for any fixed finite list of rational $z\ne\pm1$ interpreted in the prime field,

~~~math
 \boxed{\displaystyle
     H_*(U_m+z x^{m-1+a}V_m)\ge \lambda-\tfrac12 |a|s-o(\lambda)
                                      \qquad (|a|\le m).}            \tag{2}
~~~

Thus throughout $`|a|=o(m)`$ every such coefficient gives full leading entropy. Below we also give a sumset obstruction that uses only the scalar powers.

The [earlier results on reflected sums](../2026-12-17/ordinary-and-reflected-subset-sums-at-the-width-determined-by-the-original-rate.md) concerned products at selected widths. The [palindromic ratio threshold](../2026-12-16/when-differences-of-palindromic-binary-sums-realize-every-slope.md) gives collision tests. Here we control individual scalar laws over the entire range of centers, with no product counting.

## Estimates on intervals

Use the plane vectors $`v_j=(x^j,x^{-j})`$ even at negative integer sites. For a consecutive integer interval $J$ write $`B_J`$ for its unmasked set of binary sums of $`v_j`$. Write $`B_J^{[b]}`$ for the corresponding set with integer coefficients of absolute value at most a fixed $b$. Translating the interval applies an invertible diagonal linear map. For $`w=|J|\ge n/3`$ we have, uniformly,

~~~math
 \begin{aligned}
    \ln |B_J|&=(1+o(1))\min(ws,2\lambda),
    \\ \ln |B_J^{[b]}|&\le (1+o(1))\min(ws,2\lambda).
 \end{aligned}                                                       \tag{3}
~~~

For the upper bound use the native support bound in the [proof of (4) for ideal quotients](one-random-set-of-powers-for-all-ideal-quotients.md#the-sharp-density-for-a-typical-mask) after translating the digit alphabet by $b$. The lifted reciprocal polynomial vanishes at both $x$ and $x^{-1}$. At its root the log measure is $H\sim s$ and the error parameter $X=o(ns)$. The native upper bound is $`wH+O_b(X+(H+X/(nH))wH)`$, and the ambient plane gives the other bound. The lower bound uses (4) there at density one and the ideal of index $p^2$ for the two roots. That theorem applies also from $n/3$, since $wH\gg nH\gg X$ here with $X/(nH)\to0$.

We need the following local use of the same mask estimate. Put $M=\lfloor\lambda/s\rfloor$. With probability tending to one the negative log maximum mass of the paired sum on every interval $J\subseteq[0,2M+2)$ of length $w\ge n/3$ with left endpoint at most $4w$ is at least

~~~math
                        (1-o(1))\min(ws,2\lambda)                   \tag{4}
~~~

for all $q\ge s/\ln2$. The [fixed-width exceptional probability in the proof of (4)](one-random-set-of-powers-for-all-ideal-quotients.md#the-sharp-density-for-a-typical-mask) is $`e^{-c_\tau wH}`$ for each fixed relative tolerance $\tau>0$, before summing over the widths. Translate each interval to the origin. The marginal mask has the required law, and increasing $q$ can only lower the maximum mass by convolution. Summing $`(4w+1)e^{-c_\tau wH}`$ over $w\ge n/3$ gives $o(1)$ since $nH\gg\ln n$ with ratio tending to infinity by the [degree lower bound](the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant). Let the tolerance tend to zero by a diagonal choice. This does not require an upper bound on $\lambda$ in terms of $n$.

## Reflection and the two disjoint halves

For an integer $i$ let

~~~math
 R_i(u,v)=(x^i v,x^{-i}u),\qquad A(u,v)=(xu,x^{-1}v).
~~~

Thus $`R_i v_j=v_{i-j}`$ and $`A v_j=v_{j+1}`$. Use $i=m-1+a$ and $`B=B_{[0,m)}`$. The image $`(1\pm R_i)B`$ lies in an eigenline of $`R_i`$, and its first coordinate determines the vector. This eigenline and its image under $A$ are distinct since $x^2\ne1$. Hence for either sign the sum of $`(1\pm R_i)B`$ with its $A$-image has cardinality $`|(1\pm R_i)B|^2`$. It lies in a bounded alphabet on an interval of length $`m+|a|+1`$. Now (3) gives the upper bound of (1).

For $m\ge2M$ the first $2M$ positions already give negative log maximum mass $(2-o(1))\lambda$ in the plane by (4). Adding the remaining sites cannot decrease this number. Any nonzero linear projection has fibers of size $p$, giving the lower bound in (1) for every slope at these widths.

Take $`n\le m<2M`$. Within $[0,m)$ take the longer of the two intervals strictly to the left and right of $i/2$. Its length is $`\lfloor(m+|a|)/2\rfloor`$. Take the part of it closest to $i/2$ of length

~~~math
               w=\min\{M,\lfloor(m+|a|)/2\rfloor\}
~~~

and call this interval $J$. Its starting position is at most $4w$. The intervals $J$ and $i-J$ are disjoint and form a block of $2w$ consecutive positions, possibly with a single additional central position missing. Thus, writing $`E=B_J`$,

~~~math
           \ln|E+R_i E|\ge (2-o(1))ws .
~~~

Indeed filling one missing position increases the cardinality by at most two, so (3) applies.

The following inequality makes the comparison apply to every fiber.

~~~math
    |(E-E)\cap R_i(E-E)|\ |E+R_i E|\le |E+E-E|^2 .                     \tag{5}
~~~

Fix one decomposition $`e+R_i f`$ of each represented sum. For every $z$ in the intersection, send the sum and $z$ to $`(e+z,R_i f-z)`$. The resulting pair determines the sum and then $z$. Its coordinates belong to $E+E-E$ and $`R_i(E+E-E)`$ respectively. By (3) the right side of (5) is at most $\exp((2+o(1))ws)$.

Two points in $E$ having the same first coordinate after $`1\pm R_i`$ differ by a vector in the intersection. Hence the size of every such fiber is $\exp(o(ws))$. Apply (4) on $J$ and then add the remaining independent summands on $[0,m)$. This proves (1) simultaneously, since $`ws=\min\{\lambda,(m+|a|)s/2\}+O(s)`$.

## A coefficient away from the two signs

Work at $m=M$. Write $i=M-1+a$ and $z=c/d$ with integral $c,d$, $d\ne0$. The map $`d+cR_i`$ is invertible for large $p$ since $d^2-c^2\ne0$. It sends $B$ injectively into $`B_J^{[b]}`$ for some fixed $b$ and an interval $J$ of length $`M+|a|`$ containing $[0,M)$.

Every first-coordinate fiber of $`B_J^{[b]}`$ has size at most $`\exp(|a|s+o(\lambda))`$. Indeed if $F$ is one such fiber, add to it one representative of each first coordinate in $B$. The sums are distinct, and (3) bounds their number by $`\exp((M+|a|)s+o(\lambda))`$. There are $\exp(\lambda-o(\lambda))$ such representatives by the [one-root estimate (6)](one-random-set-of-powers-for-all-ideal-quotients.md#at-a-single-prime) at density one. This proves the claim. The masked sum has maximum mass at most $\exp(-\lambda+o(\lambda))$ on the plane by (4). Applying the invertible map and taking the first coordinate gives (2) with $`|a|s`$ in place of $`\tfrac12|a|s`$. We obtain the displayed coefficient below.

## An obstruction involving scalar sumsets

Keep $m=M$. Use the unmasked scalar set $C$ of sums on this interval with palindromic binary digits. Then

~~~math
      |C|=p^{1/2+o(1)},\qquad
      |C+x^j C|=p^{1-o(1)}
                           \quad(1\le |j|=o(M)).                    \tag{6}
~~~

Indeed the lower half of the first assertion follows by taking the first $\lfloor M/2\rfloor$ sites in the proof of (1) with $a=0$ and the plus sign. The upper bound follows from the same reflection argument, allowing the one middle digit separately. For the second assertion place $C$ in the plane via the unique lifted points $(u,x^{1-M}u)$ from the corresponding palindromes. The sum of this set and its $A^j$ image has size $`|C|^2`$ since the two lines are distinct. In fact $x^{2j}\ne1$, since otherwise some multiple $a$ of $`2|j|`$ in $`[M-2|j|,M]`$ would give the same projection in (1) as $a=0$, contradicting the formula. Projecting to the first coordinate costs at most $`\exp(|j|s+o(\lambda))`$ by the same fiber bound as for (2). This proves (6).

## A restriction on all the projection sizes

At $m=M$ the following inequality holds simultaneously for all slopes in the prime field. For $z\ne0$ put

~~~math
 P_z=\{u+x^{M-1}zv:(u,v)\in B\},\qquad
 h(z)=\frac{\ln (|P_z|\,|P_{-z}|)}{\lambda}-1 .
~~~

Thus $h(z)\ge-o(1)$ by the invertibility of the pair of projections and $`\ln |B|=\lambda+o(\lambda)`$. Also $`h(\pm x^a)=|a|/M+o(1)`$ for $`|a|\le M`$. For any fixed list of nonzero rational coefficients $`c_1,\ldots,c_l`$,

~~~math
 \boxed{\displaystyle
       \sum_{j=1}^l c_j z_j=0,\qquad \sum_{j=1}^l c_j/z_j\ne0
           \quad\Longrightarrow\quad
                        \sum_{j=1}^l h(z_j)\ge1-o(1).}              \tag{7}
~~~

In fact $`|P_z|=p^{o(1)}|P_{-z}|`$ uniformly. Also for **every** slope the logarithm of the unmasked support agrees up to $o(\lambda)$ with every entropy of the masked projection on the same event as (1). In particular for fixed $\eta>0$, the set where $`|P_z|\le p^{2/3-\eta}`$ contains no triple $z,w,z+w$ unless $z/w$ is a primitive cube root of unity. Indeed $1/z+1/w=1/(z+w)$ forces $z^2+zw+w^2=0$. This set also has no nonconstant three-term arithmetic progression since $z+w=2v$ and $1/z+1/w=2/v$ imply $z=w=v$.

To prove (7) clear denominators. Write $`T_z=\mathop{\mathrm{diag}}(z,z^{-1})`$. We have
$`T_z B=R B`$ where $R(u,v)=(x^{M-1}zv,x^{1-M}z^{-1}u)$ since ordinary word reversal preserves $B$. The two scalar projections defining $h(z)$ carry $R$ to multiplication by $1$ and $-1$ respectively. For each fixed integer $c$ this gives

~~~math
                    |B+cT_z B|\le p^{1+h(z)+o(1)} .
~~~

Indeed the images lie in the corresponding projections of $`B_{[0,M)}^{[1+|c|]}`$. For any linear projection $\pi$ the projected bounded alphabet has size at most $`p^{o(1)}|\pi B|`$. To see this add representatives of its different projected values to a largest fiber of $\pi$ on $B$. This fiber has size at least $`|B|/|\pi B|`$, all resulting sums are distinct, and (3) bounds their number by $p^{1+o(1)}$.

In fact

~~~math
      \ln |B-T_z B|=(1+h(z)+o(1))\lambda,\qquad
      h(zw)\le h(z)+h(w)+o(1).
~~~

For the reverse estimate let $`D=B_{[0,M)}^{[2]}`$. The set $D-RD$ contains $(1+R)B+(1-R)B$, of size $`|P_z|\,|P_{-z}|`$ by independence of the two eigenlines. On the other hand $`|D-RD|\le p^{o(1)}|B-RB|`$. Indeed add representatives in $D^2$ of the distinct values of $(u,v)\mapsto u-Rv$ to a largest fiber on $B^2$. All resulting pairs are distinct in $(D+B)^2$ of size $p^{2+o(1)}$, while the fiber has size at least $`|B|^2/|B-RB|`$. This proves the formula. The inequality follows from the Ruzsa triangle inequality with intervening set $`T_z B`$ and $`T_{zw}=T_zT_w`$.

For the sign symmetry write $`\pi_z(u,v)=u+x^{M-1}zv`$. Then $`\pi_z(A-A^{-1})=(x-x^{-1})\pi_{-z}`$. The set $(A-A^{-1})B$ lies in a bounded alphabet after adding one position at each end. Its $`\pi_z`$ image therefore has size at most $`p^{o(1)}|P_z|`$ by the same argument, since (3) also applies on the enlarged interval. The factor $x-x^{-1}$ is nonzero. Interchange the signs to prove the claim. For any projection $\pi$ each fiber on $B$ has size at most $`|B+B|/|\pi B|`$ by adding representatives of distinct projected values. Multiplying this by the bound $p^{-1+o(1)}$ in (4) on the mass of any point gives a projected atom bound of $`p^{o(1)}/|\pi B|`$. This proves the entropy assertion uniformly.

Choose a subset $E\subseteq B$ of representatives of all second coordinates, of size $p^{1-o(1)}$ by the one-root bound. Map $B^l\times E$ into $`\prod_j(B+c_j T_{z_j}B)`$ by

~~~math
                    (b_1,\ldots,b_l,e)\mapsto
                         (b_j+c_j T_{z_j}e)_{j=1}^l .
~~~

The sum of the outputs equals $`\sum_j b_j`$ plus a nonzero scalar times the second coordinate of $e$ in the vertical direction. Thus the first coordinate of $`\sum_j b_j`$ is fixed. As in the proof of (2) this leaves only $p^{o(1)}$ possible values of that sum, since it belongs to a fixed bounded alphabet. Each possibility determines $e$ and then all $`b_j`$. The product of image sizes is therefore at least $p^{l+1-o(1)}$, proving (7).

To finish (2) take $z\ne 0,\pm1$ rational and apply (7) to $zx^a$ and $x^a$ with coefficients $1,-z$. This gives $`h(zx^a)\ge1-|a|/M-o(1)`$. Use the sign symmetry and entropy assertions to conclude. The case $z=0$ is the one-root estimate.

A failure of (1) with $q=1$, or of (7), by a fixed exponent on a positive upper density of the original minimizing scales would give a uniform positive growth rate. We have not excluded the simultaneous occurrence of these projection sizes.
