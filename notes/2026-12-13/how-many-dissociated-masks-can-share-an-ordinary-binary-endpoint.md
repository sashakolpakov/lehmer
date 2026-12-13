# How many dissociated masks can share an ordinary binary endpoint

Write $H=\ln M(\alpha)$ for a nontorsion algebraic unit and $d=[\mathbb Q(\alpha):\mathbb Q]$. Take a sequence with $H\to0$, $nH\to\infty$ and $d\ln(2n)=o(nH)$. Set $L=\ln(1/H)$, and assume $L=o(nH)$. These are conditional asymptotics for possible small-measure sequences. At width $n=\lceil\log_2p\rceil$ they apply verbatim at every scalar reduction of the chosen unit.

A mask $J\subset[0,n)$ is dissociated when its $2^{|J|}$ submasks give distinct ordinary binary sums. First suppose the largest conjugate modulus is $e^{(1+o(1))H}$, allowing inversion of the unit. This includes Salem numbers. For fixed $u>0$ and $k\sim unH$, the number $D_{n,k}$ of dissociated masks of size exactly $k$ satisfies
```math
 \ln D_{n,k}=(u+o(1))nHL\quad (u\ln2<1),
 \qquad D_{n,k}=0\text{ eventually}\quad (u\ln2>1).                    \tag{1}
```
At subcritical $u$, some ordinary endpoint has $(u+o(1))nHL$ as the logarithm of its number of representations by such masks. Each individual representation allows every submask to be decoded. Ambiguity between different masks therefore persists at the full leading mask-count exponent.

At the smaller weight $s\sim\lambda nH/L$ with $0<\lambda<\infty$, one can choose a single family closed under taking submasks, on which evaluation is injective, containing
```math
          \exp\big((\min(\lambda,1)+o(1))nH\big)                         \tag{2}
```
words of weight exactly $s$. This reaches the upper bound even for the unrestricted original layer at exponential order. The construction uses slots of distinct original positions. Each slot may be empty or contribute one of its positions, independently. In particular a position selected in any word can be erased without losing joint decodability across the whole family. The same conclusion holds with several expanding conjugates under the balanced growth conditions below. The earlier exact-layer bound for a positive Salem number used one movable position per cell and fixed padding. [Previous exact-layer construction](../../solved-conjectures/research/lehmer-mahler-measure/sampling-powers-at-a-prescribed-weight-in-the-prime-cycle.md#exact-layers-with-many-endpoints-and-high-shannon-entropy)

## Counting the larger masks

Put $h=\ln\max_\sigma|\sigma\alpha|$. Every mask whose consecutive positions differ by at least $g=\lceil\ln2/h\rceil$ is dissociated. Indeed at a largest differing term the earlier absolute values sum strictly below its modulus by the finite geometric series. There are exactly $\binom{n-(g-1)(k-1)}{k}$ such masks when the upper argument is at least $k$. If $u\ln2<1$ its upper argument is $(1-u\ln2+o(1))n$. Taking logarithms and comparing with $\binom nk$ gives (1) in this range.

In the opposite range every native binary support has size at most $\exp(nH+O(d\ln(2n)))$. To see the uniform constant in this bound, put the Minkowski coordinates in intervals or disks of radius $n\max(1,|\sigma\alpha|)^{n-1}$. Grid cells of sufficiently small fixed side cannot contain two distinct algebraic integers because the norm of their difference has absolute value at least one. Counting cells gives the bound. A dissociated mask would require $2^k$ endpoints. The same support bound divides $D_{n,k}$ in the pigeonhole lower bound for the most frequently represented endpoint. At a scalar root at the given prime width all ordinary comparisons lift under the stated hypotheses: every nonzero signed difference has nonzero integral norm at most $n^d e^{(n-1)H}<p$ eventually. Inversion reverses the sites and scales all endpoints by one common unit.

## One moving position per slot

Keep the same expanding conjugate, without any restriction on its argument. Use blocks of length
```math
       D=\left\lceil (L+3\ln(2+L))/h\right\rceil .
```
In the initial $w=\lfloor1/h\rfloor$ sites of a block allow one selected site or none. When two choices differ, the absolute difference at the conjugate, after dividing by its power at the block start, is at least $\min(1,e^h-1)$. This follows by taking the difference of the moduli for two distinct sites. Its absolute value is also bounded above by an absolute constant. At the last differing block all earlier block differences, after rescaling, total at most $O((e^{hD}-1)^{-1})=o(h)$. Hence all these choices decode jointly.

For exact weights above the number of blocks, additional singleton slots are convenient. Fix an integer $a>2+2\lambda$ and reserve $a$ singleton sites later in each block, whose positions measured from the block start are $\lceil jC/h\rceil$, $1\le j\le a$, with a fixed large $C$. Each singleton may independently be omitted. The absolute value of each nonzero local difference is at least $\min(1,e^h-1)$. Indeed, if a singleton changes, its latest changed contribution exceeds all earlier ones together by at least one using the geometric separation and the bound on the moving slot. All block differences have absolute value $O_{a,C}(1)$ in these rescaled coordinates, so the preceding global proof still applies. For large $L$ every singleton fits in its block.

There are $b=\lfloor n/D\rfloor\sim nH/L$ moving slots, each with $w\asymp1/H$ options besides a blank. Choose $\min(b,s)$ prescribed moving slots and any $s-\min(b,s)$ fixed singleton slots. This gives at least $w^{\min(b,s)}$ mutually distinguishable words. The whole family with unrestricted slot choices is downward closed. The trivial upper bounds $\binom ns$ and $\exp(nH+o(nH))$ have minimum with logarithm $(\min(\lambda,1)+o(1))nH$. This proves (2).

## Several expanding conjugates in the same word

Here is a version where no individual conjugate need carry the full logarithmic measure. Choose $r$ distinct expanding conjugates, closed under complex conjugation, of the form $e^{Hz_i}$ with $|z_i|\le C$, $\Re z_i\ge\eta>0$, for fixed $C,\eta$ and $r$. The nodes may approach each other with no lower bound on their mutual distances. Write $`b_* = \min_i\Re z_i`$. There is a downward-closed family jointly decoded by the ordinary endpoint with at least
```math
               \exp\big((\min(\lambda,rb_*)+o(1))nH\big)                \tag{3}
```
words of exact weight $s$. In particular (2) holds if $`rb_*\to1`$. This allows several positive real or conjugate-paired near-positive expansions of comparable rates. Replacing the unit by its inverse or taking the indicated list after changing its sign gives the same conclusion for inversion, and for a sign change one may simply use only the even positions. In the latter version use $2H$ as mesh and one site every two original positions, provided the squared selected conjugates are distinct; the block count per original length has the same leading coefficient.

To prove (3) work in the real polynomial space of degree less than $r$, using reduction modulo $Q(Z)=\prod_i(Z-z_i)$. Let $T$ be multiplication by $Z$ there, and let $v$ represent the constant one. In coefficient coordinates $v,Tv,\ldots,T^{r-1}v$ are the standard basis. All these companion matrices form a bounded family; its closure allows multiplicities of the nodes. Put $E(u)=\exp(uT)v$. Evaluation at the nodes gives $e^{uz_i}$, and for distinct nodes this is an injective reading of the coefficient vector. All estimates below stay uniform when nodes in the closure coincide. The vector for the position $i$ is $E(Hi)$ and a shift of the block multiplies it by the corresponding matrix exponential. [Related divided-difference estimates for sparse random masks](sparse-random-power-sums-with-several-expanding-conjugates.md#a-cost-for-each-bin-whose-fourier-mean-is-large)

Use $r$ disjoint small open time intervals centered at $a_1,\ldots,a_r>0$ for the moving slots. Add $a$ deterministic optional times $a_{r+1},\ldots,a_{r+a}$ with $a>2+2\lambda/\eta$. One can choose these times, the intervals, and positive constants uniformly for the whole compact matrix family so that the following hold.

- Changing the set of occupied slots changes the vector sum by at least a fixed positive distance.
- Within any fixed set of occupied slots, the vector sums at two configurations have distance at least $c$ times the maximum displacement among their moving times.

Here and below time is measured from the current block start. For details take all centers $a_j=\delta 3^{j-r-a}$ with $\delta>0$ a sufficiently small constant. For differing occupied patterns the center difference is $\sum c_jE(a_j)$ with $`c_j\in\{-1,0,1\}`$ not all zero. If $\sum c_j\ne0$, its constant term in the Taylor expansion in $\delta$ has norm at least one. Otherwise its first-order term is $(\sum c_j a_j)Tv$, with $|\sum c_j a_j|\gg_{r,a}\delta$ by the powers of three, and $`\|Tv\|`$ bounded below. The quadratic error is uniform. For the second assertion, the $r$ columns $E'(a_j)=T E(a_j)$ on the moving slots form a uniformly invertible matrix. Indeed $|\det T|\ge\eta^r$, and the determinant of $E(a_1),\ldots,E(a_r)$ has leading coefficient in $\delta$ equal to the Vandermonde determinant on the distinct fixed $a_j/\delta$ divided by $\prod_{k=0}^{r-1}k!$, at order $r(r-1)/2$. This follows by expanding the columns and using the displayed power basis. All remaining Taylor coefficients are uniformly controlled on the compact family. After fixing $\delta$, choose the intervals sufficiently small. The averaged derivative columns on any two times in each slot then remain within a fixed small operator distance of the invertible center matrix. The bound applies also when some slots are blank by setting the corresponding displacement to zero. Rounding the singleton times to the mesh $H\mathbb Z$ preserves both assertions for small $H$.

The times in a moving slot range over the mesh $H\mathbb Z$ in its interval. Each slot has $\asymp 1/H$ position choices. In these coordinates distinct local allowed words have vector differences of norm at least $cH$, and all local vector differences have norm at most a constant. Use blocks of length $`D=\lceil(L+(r+2)\ln(2+L))/(Hb_*)\rceil`$. Uniformly in the matrix and $u\ge0$ one has
```math
                   \|\exp(-uT)\|\le C_{r,C}(1+u)^{r-1}e^{-b_* u}.
```
For example take a unitary triangularization over the complex numbers. Expanding the exponential of the diagonal plus its strictly upper-triangular part by iterated integration gives at most $r$ terms, each bounded by $`e^{-b_*u}(C' u)^j/j!`$ for $0\le j<r$. In the coordinates of the last differing block the sum of all earlier differences is thus $`O((1+HD)^{r-1}e^{-b_*HD})=o(H)`$, which cannot cancel its local difference. The resulting native sums are distinct. There are $`(r b_*+o(1))nH/L`$ moving slots in total, and enough singleton slots to reach $s$. The same exact-weight choice as above proves (3). Modular injectivity follows from the signed-word norm bound already given.

The slot construction also applies through radicals of full relative degree. If $\gamma^q=\alpha$ with $[\mathbb Q(\gamma):\mathbb Q(\alpha)]=q$, the $q$ residue classes of sites give independent copies of the problem at $\alpha$. Use the indicated slots separately in each class and take their product. The measure logarithm stays $H$. For growing $q$ one needs $qL=o(nH)$ to absorb the lost partial blocks, and the same degree hypothesis for prime transfer using $\deg\gamma$.

## Recovering the full selected mass at a sublinear weight

For each fixed $\eta>0$ set $H_\eta=\sum_{\log|\sigma\alpha|\ge\eta H}\log|\sigma\alpha|$, counting complex embeddings separately. Under the hypotheses of the first paragraph there are an integer $s=o(nH)$ and a family $\mathcal C$ of masks of this same size with the following properties.

- Every mask in $\mathcal C$ is dissociated.
- Different masks in $\mathcal C$ have different ordinary binary endpoints.
- The number of these endpoints satisfies
```math
                \log|\mathcal C|\ \ge\ n H_\eta-o(nH).                    \tag{4}
```

The exponent in (4) includes the sum of the selected radii even if they are unequal, and their arguments are unrestricted. The family need not permit erasures across different words. If $\lim_{\eta\downarrow0}\liminf H_\eta/H=1$, a diagonal choice gives $s=o(nH)$ with $\log|\mathcal C|=(1+o(1))nH$. In particular this applies when a bounded number of expanding embeddings carry $H-o(H)$ in total. The inequality $s=o(nH)$ concerns the number of ones per mask, while the entropy in (4) counts distinct endpoints.

### Packing the image of one block

First work with a mesh $h\to0$ and $r$ distinct nodes $e^{hz_i}$ closed under complex conjugation, with $\eta\le\Re z_i\le1$ and $|z_i|\le C$. Write $b=\max_i\Re z_i$ and $c=\sum_i\Re z_i$. For a lane of $N$ sites assume $\ell=\log(1/h)=o(Nh)$. The real companion matrix $T$, the vector $E(u)$, and the $r$ moving slots can be chosen as above with no extra singleton slots. Take precisely one site from each of the $r$ slots. The map from the $r$ real slot times to the local sum is
```math
          \Phi(u_1,\ldots,u_r)=\sum_{j=1}^r E(u_j).
```
Its image contains a ball of fixed positive radius whose preimages have a fixed positive distance from the boundary of the allowed slots. Indeed, on a small ball around the center configuration its derivative differs from its central value $A$ by less than $`1/(2\|A^{-1}\|)`$ uniformly in the matrix family. Solving for the displacement by fixed-point iteration with this linear part covers a ball of uniform radius centered at the central image. The preimage ball may be chosen strictly inside the slots.

For all sufficiently small $h$ set
```math
 D=\left\lceil\frac{\ell-(r+2)\log(2+\ell)}{bh}\right\rceil,\qquad K=hD .
```
The ellipsoid obtained by applying $e^{KT}$ to the image ball has volume a fixed positive constant times $e^{cK}$, since $`\mathop{\mathrm{tr}}T=c`$. Choose a maximal collection of points in the ellipsoid whose pairwise distances are at least $A_0$, for a sufficiently large fixed $A_0$. The $A_0$-balls about the points cover the ellipsoid, so there are at least $c_0e^{cK}$ points. Represent each by slot times and round its preimage times to the mesh $h\mathbb Z$. Bounded derivatives and the triangular exponential estimate give an error in the transformed chart bounded by
```math
     O\big(h\|e^{KT}\|\big)
       =O\big(h(1+K)^{r-1}e^{bK}\big)=o(1).
```
Consequently any two rounded sums $v_1,v_2$ in this block dictionary have $`\|e^{KT}(v_1-v_2)\|\ge A_0-o(1)`$. Their untransformed norms are uniformly bounded.

Put independent copies of the dictionary at sites $0,D,2D,\ldots$ in the complete blocks. In coordinates based at the last differing block and multiplied by $e^{KT}$, differences at all earlier blocks together have norm at most
```math
       B\left(1+\sum_{j\ge1}(1+jK)^{r-1}e^{-\eta jK}\right)
```
for a constant $B$ independent of $A_0$. The untransformed immediately preceding block gives the first term. Choose $A_0>3B$ to get global injectivity for small $h$. Each full mask is also internally dissociated. At the last block having a nonzero signed submask difference, the differing occupied patterns give untransformed norm at least a fixed positive constant by the slot argument. Earlier block contributions in these coordinates have total norm $o(1)$.

Each word has exactly $r\lfloor N/D\rfloor$ ones. The logarithm of the dictionary product size is at least
```math
    \left\lfloor N/D\right\rfloor(cK+\log c_0)
          \ \ge\ Nhc-O(K+Nh/K)=Nhc-o(Nh).
```
In particular the weight is asymptotic to $rbNh/\ell$. For near-positive conjugates with $h=H$, the order $O(nH/L)$ suffices even for unequal selected rates.

### Arbitrary arguments and coinciding powers

Start on any subsequence and pass to one on which the number $r$ of selected original embeddings is fixed, using $r\le1/\eta$. If $r=0$, take just the empty mask. For $r>0$ there are positive integers $q$ on a further subsequence with $h=qH\to0$ and all the selected arguments of $\alpha^q$ bounded by $O(h)$ modulo $2\pi$. For completeness, take a local Hausdorff limit of the closed subgroups generated by $(H,\theta)$ in $\mathbb R\times\mathbb T^r$, where $\theta$ is the original vector of arguments in turns. The limit subgroup projects onto $\mathbb R$ by rounding times to multiples of $H$ and compactness of the torus. Its identity component projects nontrivially because a Lie group has countably many components here. Its Lie algebra therefore contains $(1,w)$, and the subgroup contains $(t,tw)$ for each $t$. Approximate these points for $t=1/m$ with errors $o(1/m)$ along a diagonal to obtain $q$. [Power selection and independent residue classes](how-several-expanding-conjugates-control-the-same-arc-count.md#restoring-the-arguments-and-the-original-unit)

Write $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$. Each embedding of the smaller field has exactly $e$ extensions. Selection by modulus includes either all or none of these, so there are $r'=r/e$ distinct selected nodes of $\alpha^q$. In particular $e\le r$, and $e\le q$ since $\alpha$ is a root of $X^q-\alpha^q$. After another subsequence $e$ is fixed. Write the selected nodes as $e^{hz_i}$ using the branches near one. The bounds in the packing argument hold, with real parts summing to $c=H_\eta/(eH)$. Use the dictionary in each lane of sites $qj+i$ for $0\le i<e$ and $0\le j<N=\lfloor n/q\rfloor$. Here $Nh\sim nH$ and $\log(1/h)\le L=o(nH)$. The elements $1,\alpha,\ldots,\alpha^{e-1}$ are independent over the smaller field. Equality of total readings therefore implies equality of every lane reading, also for comparisons between submasks of an individual word. The product of the $e$ dictionaries has one common weight $er'\lfloor N/D\rfloor=o(nH)$, and its logarithmic size is at least $eNhc-o(nH)=nH_\eta-o(nH)$. The original signed-word norm bound transfers both injectivity properties to the prime cycle.

To obtain (4) along the entire initial sequence, minimize over all such constant-weight families the sum of $s/(nH)$ and the positive part of $H_\eta/H-\log|\mathcal C|/(nH)$. Every subsequence has a further subsequence along which the minimum tends to zero, so the minimum tends to zero. The same argument with successively smaller fixed cutoffs gives the asserted diagonal conclusion when the captured fraction tends to one.

For counts of complete words a shorter-power argument sharpens the arbitrary-angle weight to $O_\eta(nH/L)$, with the same selected mass and a prescribed-layer extension. [Uniform sparse-layer order at arbitrary angles](an-exact-sparse-weight-captures-every-fixed-portion-of-the-expanding-spectrum.md)

A uniform Lehmer gap still requires an ordinary support lower bound with positive exponent per original site. The available exponents per site in (2) and (4) scale with the logarithmic Mahler measure itself.
