# Ordinary word fibers with dissociated binary digit lists at every stride

Write $`Y_n(x)`$ for the number of ordinary subset sums of $`1,x,\ldots,x^{n-1}`$, with $`n=\lceil\log_2p\rceil`$ in $`\mathbb F_p`$. Fix any nontorsion algebraic unit $`\beta`$ of log Mahler measure $`H<\log2`$. The native support rate $`\lambda(\beta)=\lim_{t\to\infty}t^{-1}\log Y_t(\beta)`$ exists by subadditivity and satisfies $`\lambda(\beta)\le H`$. Fix $`0<b<1`$, $`D=\lfloor\sqrt n/3\rfloor`$ and $`m=\lfloor b\log_2p/D\rfloor`$.

At a positive density of primes there is a multiplier $`x`$ of order at least $`n`$ with the following properties simultaneously.

* The ordinary support satisfies $`n^{-1}\log Y_n(x)\to\lambda(\beta)`$. In fact the partition of all binary words into equal-endpoint classes is a Cartesian product of the native partitions at $`\beta`$ described below.
* For **every** $`1\le w\le(n-1)/D`$, all subset sums of the list $`(2^j x^{iw})_{0\le i\le D,\,0\le j<m}`$ are distinct. Each list thus has $`p^{b+o(1)}`$ endpoints.
* Fix $`L\ge1`$ and $`C>0`$. For every $`1\le t\le C\sqrt n`$, the ordinary digit cube
  $`V_{t,L}=\{\sum_{i<t}a_ix^i:0\le a_i\le L,\ a_i\in\mathbb Z\}`$ has $`(L+1)^t`$ elements. Every affine arithmetic progression of length at most $`\sqrt p\exp(-C'\sqrt{\log p})`$ meets it in at most $`L+1`$ points, for a constant $`C'`$ depending on $`L,C`$. This maximum is attained on the first digit for large $`p`$. For binary digits the exponent $`1/2`$ is sharp: any three distinct residues are contained in some affine progression of length $`O(\sqrt p)`$.

In particular, an absolute positive lower bound for the original binary rate **just on the multipliers where every listed stride is dissociated**, even with $`b`$ fixed arbitrarily close to one, would already give a positive uniform lower bound for $`H`$. If the gap fails, arbitrarily small ordinary rates occur with all those near-full lists dissociated. Conversely a positive measure gap implies a positive ordinary rate on all eligible inputs by the all-prime inverse theorem. This complements the criterion in which one needs to **prove** the asserted dissociation for every eligible input. [Two-stride binary-list criterion](a-single-short-polynomial-on-two-prescribed-readings-of-the-prime-word.md#two-scalar-lists-of-binary-subset-sums) · [All-prime inverse estimates](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

## Realizing the exact ordinary word partition

Let $`P`$ be the monic minimal polynomial of $`\beta`$, of degree $`d`$. For each $`n`$ choose a prime $`k\in[n^{2/3},2n^{2/3}]`$. For all sufficiently large $`n`$, $`P(T^k)`$ is irreducible. Indeed if $`\gamma^k=\beta`$, $`K=\mathbb Q(\beta)`$, and $`e=[K(\gamma):K]<k`$, the relative norm gives $`N(\gamma)^k=\beta^e`$. Since $`k`$ is prime, Bézout then gives a $`k`$th root of $`\beta`$ in $`K`$. Such roots are impossible for arbitrarily large $`k`$. They would have degree at most $`d`$ and bounded measure, hence range over a finite set by the elementary coefficient bound. Their positive absolute heights $`h(\beta)/k`$ are distinct. Thus $`e=k`$ eventually, proving irreducibility and independence of $`1,\gamma,\ldots,\gamma^{k-1}`$ over $`K`$.

Take primes splitting completely in the splitting field of $`P`$. Exclude those with $`k\mid p-1`$. On each dyad $`[X,2X]`$, splitting at the binary widths makes $`k`$ constant on each of at most two pieces. The Brun–Titchmarsh inequality then gives $`O(X/(k_{\min}\log X))`$ excluded primes, where $`k_{\min}`$ is the smaller such $`k`$. Choose a reduced root $`y`$ of $`P`$ and its unique $`k`$th root $`x`$ in $`\mathbb F_p`$. The order of $`x`$ equals the order of $`y`$. If the latter is $`r`$, the norm gives $`p\le 2^d e^{rH}`$, so $`r\ge n`$ eventually. The splitting primes have positive natural density and all exclusions here and below have density zero. [Brun–Titchmarsh, Lemma 10.1](https://math.dartmouth.edu/~carlp/aks0328.pdf#page=30) · [Chebotarev density theorem](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf)

For any difference $`R`$ of two ordinary binary words, $`\|R\|_1\le n`$. The measure of $`P(T^k)`$ equals $`e^H`$. Thus a nonzero resultant of $`R`$ and $`P(T^k)`$ has absolute value at most $`n^{kd}e^{nH}<p`$, since $`kd\log n=o(n)`$. Equality at $`x`$ is equivalent to equality at $`\gamma`$. Grouping the bits by their exponent modulo $`k`$ and using the independence over $`K`$, equality holds exactly when each of the $`k`$ resulting ordinary $`\beta`$-words has the same value as its counterpart. In particular, with $`t_i=\lceil(n-i)/k\rceil`$ for $`0\le i<k`$,

~~~math
                     Y_n(x)=\prod_{i=0}^{k-1}Y_{t_i}(\beta).
~~~

Since $`\min t_i\to\infty`$ and $`\sum t_i=n`$, this proves convergence to the stated rate. To verify $`\lambda(\beta)\le H`$, scale each conjugate coordinate of a $`t`$-bit endpoint by $`\max(1,|\beta_j|)^{-(t-1)}`$. All scaled endpoints have maximum norm at most $`t`$. A nonzero difference has maximum norm at least $`e^{-(t-1)H/d}`$ by its nonzero integral norm. Volume packing in real dimension $`d`$ gives $`Y_t(\beta)\le(1+2t)^d e^{(t-1)H}`$.

## Every stride and every choice of separated residues

More generally, take any $`I\subseteq[0,n-1]`$ of size at most $`D+1`$ whose indices are distinct modulo $`k`$. Any nonzero polynomial $`R=\sum_{i\in I}c_iT^i`$ with $`|c_i|<2^m`$ has $`R(\gamma)\ne0`$: independence over $`K`$ applies to its distinct residue classes and $`\beta\ne0`$. On a fixed dyadic width the number of candidates, including all the choices of sites, is at most

~~~math
 (n+1)^{D+1}\big(2(2X)^{b/D}+1\big)^{D+1}=X^{b+o(1)}.
~~~

For every candidate the nonzero resultant with $`P(T^k)`$ has log absolute value at most $`kd\log\|R\|_1+nH`$, polynomially bounded in $`\log X`$. Discard all its prime divisors in the dyad at a total cost of $`X^{b+o(1)}`$ primes. All the indicated boxes are now injective simultaneously. For $`I=\{0,w,\ldots,Dw\}`$, the residues are distinct since $`w<k`$, $`D<k`$, and $`k`$ is prime. The binary representation of each digit from $`0`$ through $`2^m-1`$ gives the scalar-list assertion.

## Exactly how a short progression would transfer the growth

At any prime, suppose the mixed binary list is dissociated at a stride $`w`$ with $`Dw\le n-1`$. For $`t\le w`$, suppose some progression $`z+a[0,2^m-1]`$, $`a\ne0`$, contains $`h`$ distinct members of $`V_{t,L}`$. Take an independent choice from these members on each of the $`D`$ disjoint translated blocks starting at $`0,w,\ldots,(D-1)w`$. Their sums are all distinct: subtract the common translation $`z\sum_{i<D}x^{iw}`$ and divide by $`a`$ to use box injectivity. Every resulting sum is a sum of $`L`$ ordinary $`n`$-bit endpoints, since every coordinate belongs to $`[0,L]`$. Therefore

~~~math
                         Y_n(x)\ge h^{D/L}.
~~~

In particular a progression meeting the short cube in $`\exp(\eta w)`$ points forces an ordinary positive rate whenever $`Dw\asymp n`$ and $`L,\eta`$ are fixed.

For the constructed $`x`$, all vectors in $`[0,L]^t`$ have different endpoints at $`t\le C\sqrt n`$: any nonzero difference has degree below $`k`$ and resultant with $`P(T^k)`$ of absolute value at most $`(Lt)^{kd}e^{tH}<p`$. Let $`Q=\lfloor\sqrt X\exp(-A\sqrt{\log X})\rfloor`$ on a dyad. If $`L+2`$ points of this cube were in a progression of length $`Q`$, some three of their integer input vectors $`U,V,W`$ would be affinely independent. Indeed any rational affine line contains at most $`L+1`$ integer vectors in $`[0,L]^t`$, by projection on a nonconstant coordinate. Use the vectors as coefficient lists of polynomials. The progression gives

~~~math
            a(V-U)(x)-b(W-U)(x)=0,\qquad 0<|a|,|b|\lt Q .
~~~

Affine independence makes the polynomial nonzero, and its degree is below $`k`$. Its resultant with $`P(T^k)`$ is nonzero and has logarithm polynomial in $`\log X`$. The number of candidates is at most $`(L+1)^{3\lfloor C\sqrt n\rfloor}(2Q)^2`$, since shorter digit vectors can be padded with zeros. For $`A`$ sufficiently large relative to $`L,C`$ these prime divisors together cost $`o(X/\log X)`$ primes, proving the claimed bound with an adjusted $`C'`$. Finally take any three residues $`z_0,z_1,z_2`$ and the $`p`$ pairs $`(s(z_1-z_0),s(z_2-z_0))`$ for $`s\in\mathbb F_p`$, represented in $`[0,p)^2`$. Partition each axis into $`\lfloor\sqrt{p-1}\rfloor`$ consecutive intervals of roughly equal length. Two pairs share a rectangle. Subtracting their parameters gives a nonzero dilation under which the two differences have representatives of size $`O(\sqrt p)`$. This proves the sharpness assertion.

## Progressions of higher rank, simultaneously

The preceding affine-incidence restriction extends to growing ranks. Put $`t_0=\lfloor C\sqrt n\rfloor`$ and, for $`r\ge1`$, set

~~~math
       V_r(p)=\frac1{3r!}
       \left(\frac{p}{n^8(L+1)^{(r+2)t_0}}\right)^{1/(r+1)} .
~~~

On deleting another density-zero set of primes, for every $`t\le t_0`$ and every $`r`$ simultaneously, the input vectors from $`[0,L]^t`$ mapping into any affine rank-$`r`$ progression of parameter volume at most $`V_r(p)`$ lie in a rational affine subspace of dimension at most $`r`$. In particular there are at most $`(L+1)^r`$ such inputs, by projecting onto suitable coordinates. A progression here has the form $`z+\sum_{j=1}^r a_j[0,h_j-1]`$ with positive integer $`h_j`$ and volume $`\prod h_j`$; its parameters may represent the same value. The bound applies at volume $`p^{(1-o(1))/(r+1)}`$ uniformly for $`r=o(\sqrt{n/\log n})`$.

Indeed if the affine dimension exceeded $`r`$, choose $`r+2`$ affinely independent inputs $`U_0,\ldots,U_{r+1}`$. Subtract the progression parameters of $`U_0`$ from the parameters of the others. The resulting integral matrix with $`r`$ rows and $`r+1`$ columns has a nonzero integer kernel vector $`c`$ with $`|c_i|\le r!V`$, where $`V`$ is the volume. To see this, choose independent rows and columns attaining its rank and adjoin a further column. The signed maximal minors on these columns give the relation, and each minor is bounded by $`r!`$ times the product of the selected side lengths. At rank zero a coordinate vector suffices. Thus $`R=\sum_{i=1}^{r+1} c_i(U_i-U_0)`$ is a nonzero polynomial of degree below $`t_0`$ vanishing modulo $`p`$ at $`x`$.

For $`r<t_0`$ and $`V_r(p)\ge1`$ the number of candidate polynomials at a width on $`[X,2X]`$ is at most $`(L+1)^{(r+2)t_0}(3r!\max V_r(p))^{r+1}\le2X/n^8`$. The nonzero resultants have log absolute value $`O_{\beta,L,C}(n^{5/3})`$ by the preceding bound, since $`\log\|R\|_1=O_{L,C}(n)`$. Summing over $`r<t_0`$ costs $`o(X/\log X)`$ primes. Ranks at least $`t_0`$ satisfy the assertion immediately. The estimate for growing $`r`$ follows by taking logarithms in the formula for $`V_r`$.

For each fixed $`r`$, the exponent $`1/(r+1)`$ is sharp for the affine-dimension assertion. In fact **any** $`r+2`$ residues $`z_0,\ldots,z_{r+1}`$ lie in a rank-$`r`$ progression of volume $`O_r(p^{1/(r+1)})`$. Pigeonhole on the residues $`\sum_{i=1}^{r+1}a_i(z_i-z_0)`$ with $`0\le a_i\le\lceil p^{1/(r+1)}\rceil`$ gives a nonzero integral relation $`c`$ with $`\|c\|_2\ll_r p^{1/(r+1)}`$. Divide by its content, which is invertible modulo $`p`$ for large $`p`$. The lattice $`\Lambda=c^\perp\cap\mathbb Z^{r+1}`$ has determinant $`\|c\|_2`$: a basis together with any integer vector $`u`$ satisfying $`u\cdot c=1`$ is a basis of $`\mathbb Z^{r+1}`$, and $`u`$ has perpendicular height $`1/\|c\|_2`$.

Choose a basis $`b_1,\ldots,b_r`$ of $`\Lambda`$ with $`\prod_j\|b_j\|_2\ll_r\det\Lambda`$. For completeness, choose the shortest nonzero lattice vector $`v`$ and project the lattice onto $`v^\perp`$. The projected determinant is $`\det\Lambda/\|v\|_2`$ since $`v`$ is primitive. A shortest lift of any nonzero projected vector has longitudinal component at most $`\|v\|_2/2`$ and length at least $`\|v\|_2`$. Its norm is thus at most $`2/\sqrt3`$ times its projected norm. Applying the basis bound inductively to the projection and lifting its basis proves the assertion. Modulo $`p`$, the rows $`b_j`$ form a basis of the orthogonal complement of $`c`$ because they extend to an integral unimodular basis. Hence $`(z_i-z_0)_{i=1}^{r+1}=\sum_j a_j b_j\bmod p`$ for some scalars $`a_j`$. Each integer coordinate of $`b_j`$ lies between $`-\lfloor\|b_j\|_2\rfloor`$ and $`\lfloor\|b_j\|_2\rfloor`$. These $`r`$ parameter ranges give one progression containing all the residues and of volume at most $`3^r\prod_j\|b_j\|_2\ll_r p^{1/(r+1)}`$. Applying this to the outputs of $`r+2`$ affinely independent cube vectors proves sharpness whenever $`t\ge r+1`$.
