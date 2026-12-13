# An exact sparse weight captures every fixed portion of the expanding spectrum

Let $\alpha$ be an algebraic unit of degree $d$, $H=\log M(\alpha)>0$, $L=\log(1/H)$, and $H_\eta=\sum_{\log|\sigma\alpha|\ge\eta H}\log|\sigma\alpha|$, counting embeddings separately. Take $H\to0$ and $L=o(nH)$. For every fixed $\eta>0$ there exists an integer $s$ such that
```math
   s=O_\eta(nH/L),\qquad
   \log\left|\left\{\sum_{j\in J}\alpha^j:
              J\subset\{0,\ldots,n-1\},\ |J|=s\right\}\right|
          \ \ge\ nH_\eta-o_\eta(nH).                                     \tag{1}
```
The arguments of the selected conjugates, the distances between them, and their individual radii may vary. At $n=\lceil\log_2p\rceil$ with $d\log(2n)=o(nH)$, (1) holds in $C_p$ at every scalar reduction of $\alpha$, since a nonzero difference of two readings has nonzero integral norm at most $n^d e^{(n-1)H}<p$ eventually. If $H_\eta/H$ stays bounded away from zero, the order of $s$ is optimal by the upper bound $\binom ns\le(en/s)^s$. A separate construction gives internal dissociation for every chosen mask at a weight $o(nH)$. [Dissociated exact-weight families](how-many-dissociated-masks-can-share-an-ordinary-binary-endpoint.md#recovering-the-full-selected-mass-at-a-sublinear-weight)

One can prescribe any integer weight $k$ with $\min(k,n-k)\ge C_\eta nH/L$ for a sufficiently large constant $C_\eta$. Suppose also that $d\log(2n)=o(nH)$. If $\lim_{\eta\downarrow0}\liminf H_\eta/H=1$, then every prescribed weight with $\min(k,n-k)L/(nH)\to\infty$ has $\exp((1+o(1))nH)$ endpoints. If a fixed number $R$ of embeddings carries $H-o(H)$, the same holds as soon as $\min(k,n-k)\ge(10R^3+1)nH/L$. The upper bound for the full binary cube is $\exp(nH+O(d\log(2n)))$.

## A short power and a norm for its orbit

We may assume $0<\eta\le1$ and that there are $1\le r\le1/\eta$ selected embeddings. When there are none, take $s=0$. By the simultaneous Dirichlet approximation argument there is an integer $1\le q\le H^{-1/2}$ such that the arguments of all the selected powers $\sigma(\alpha)^q$ are $O_r(H^{1/(2r)})$ modulo $2\pi$. Indeed apply the box principle to the first $Q^r+1$ multiples of the argument vector in turns with $Q=\lfloor H^{-1/(2r)}\rfloor$. Put $h=qH\le H^{1/2}$. Write $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$. Each embedding of the smaller field has $e$ extensions, either all selected or all unselected. Thus there are $t=r/e$ distinct selected powers, and $e\le q$.

Let $M$ be diagonal multiplication by these $t$ powers on conjugation-invariant tuples, a real vector space of dimension $t$. Let $v$ be the tuple of ones. Its first $t$ iterates are a real basis by the Vandermonde determinant. The logarithmic eigenvalue moduli of $M$ are in $[\eta h,h]$ and their sum is $ch$, where $c=H_\eta/(eH)$. Each eigenvalue of $M-I$ has modulus at most $\epsilon=C_r H^{1/(2r)}$.

Put $m_0=\lfloor1/h\rfloor$, and take the closed symmetric convex hull $G$ of $v,Mv,\ldots,M^{m_0-1}v$ as the unit ball of a norm. Its shape can depend on the algebraic unit. In this norm the estimates for $a\ge0$ are
```math
  \|M^a\|_G\le C_r(1+ah)^{t-1} e^{ah},\qquad
  \|M^{-a}\|_G\le C_r(1+ah)^{t-1} e^{-\eta ah}.                         \tag{2}
```
Here and below integer powers have integer exponents. To prove (2) take $m=\lfloor m_0/(2r)\rfloor$. In each progression of times $b+jm$, $0\le b<m$, the first $t$ vectors belong to $G$. The remaining vectors obey the order-$`t`$ recurrence with roots the eigenvalues of $U=M^m$. If these roots have modulus at most $\rho$ bounded above and away from zero, the $`j`$th vector of such a recurrence has norm at most $C_r(1+j)^{t-1}\rho^j$ for $j\ge0$ when the first $t$ vectors have norm at most one. In fact its generating series has denominator $\prod_i(1-z_i X)$ with $z_i$ the roots, and a numerator of degree less than $t$ with uniformly bounded coefficients. The denominator inverse has coefficients bounded by $\binom{t+j-1}{t-1}\rho^j$. Use $\rho=e^{mh}$ forward, and use the reversed recurrence with $\rho=e^{-\eta mh}$ backward, starting from the first $t$ vectors in reverse order. Since $mh$ stays between positive constants depending only on $r$, the claimed bounds follow for the images of every orbit vertex of $G$, and hence for $G$ itself.

The jumps of the polygonal path through these $m_0$ orbit vertices have $G$-norm $O_r(H^{1/(5r^2)})$. To check this, put $B=M-I$. From (2), $`\|B\|_G=O_r(1)`$. Cayley–Hamilton and the eigenvalue bound give $`\|B^t\|_G=O_r(\epsilon)`$, since every nonleading characteristic coefficient of $B$ is $O_r(\epsilon)$. For $t=1$ the jump bound follows directly. For $t\ge2$ set $J=\lfloor\epsilon^{-1/(2r)}\rfloor$. For $0\le k\le(t-1)J$, the finite-difference Taylor formula gives
```math
 \left\|M^k-\sum_{i=0}^{t-1}\binom ki B^i\right\|_G
       \le \binom kt\|B^t\|_G\max_{0\le b\le k}\|M^b\|_G
       =O_r(J^t\epsilon).
```
The remainder estimate follows by summing the $`t`$th differences of the sequence $M^k$ repeatedly. Here $Jh=o(1)$, so the left polynomial is bounded in norm at $k=0,J,\ldots,(t-1)J$ by (2). The scalar evaluation matrix for the polynomials $\binom{Jx}{i}/J^i$ at $x=0,\ldots,t-1$ tends to the invertible matrix for $x^i/i!$ at the same points. Polynomial interpolation yields $`J\|B\|_G=O_r(1)`$, which implies the asserted jump bound for every orbit vertex.

## A ball approximated by a fixed number of distinct sites

Let $G'$ be the symmetric convex hull of the chords between orbit vertices. Then $G'\subset2G$ and $G\subset C_{\eta,r}G'$. For the second inclusion, let $f$ denote the characteristic polynomial of $U=M^m$. Its coefficients are bounded and
```math
                       |f(1)|\ge (e^{\eta mh}-1)^t .
```
Writing $g(X)=(f(X)-f(1))/(X-1)$ gives $g(U)(U-I)=-f(1)I$. This expresses $v$ as a bounded combination of the $t$ chords from $U^jv$ to $U^{j+1}v$ for $0\le j<t$. Every other orbit vertex is $v$ plus a chord. This proves the inclusion uniformly.

Select a basis of $t$ chords maximizing the absolute determinant in any fixed coordinates, and use this basis as new coordinates. All chords have every coordinate in $[-1,1]$ by Cramer's rule. The unit ball $G$ is uniformly comparable to the ordinary coordinate cube, since $G'$ contains the basis vectors and their negatives. In particular the whole polygonal path is bounded in these coordinates by $B_0=O_{\eta,r}(1)$ and its jumps are $O_{\eta,r}(H^{1/(5r^2)})$.

For the $`i`$th basis chord choose the portion of the polygonal path connecting its endpoints $x_i,y_i$, traversed in the direction $y_i-x_i=\mathbf e_i$. Parametrize this portion continuously by $P_i:[0,1]\to\mathbb R^t$. Choose a fixed large integer $A>4t(2B_0+1)+4$. The path
```math
 F_i(k+u)= k y_i+(A-1-k)x_i+P_i(u),
 \quad 0\le k\lt A,\quad 0\le u\le1,
```
is continuous on $[0,A]$ and each value is the sum of $A$ path points. It stays within $2B_0+1$ in sup norm of $A x_i+(k+u)\mathbf e_i$. Hence $F(w)=\sum_i F_i(w_i)$ stays within $E=t(2B_0+1)$ of $x_0+w$ on $[0,A]^t$, with $x_0=A\sum_i x_i$. Its image contains $x_0+[E,A-E]^t$. For each target $x_0+z$ in this cube, the continuous map $w\mapsto z-(F(w)-x_0-w)$ takes $[0,A]^t$ into itself, so Brouwer's theorem gives a fixed point.

This cube contains a ball of fixed positive radius. Every point of that ball admits a representation as a translation plus a sum of $t$ points on the path, one moving term from each $F_i$. There are at most $A^t$ possible translations, since the constant terms depend only on the $t$ integer parts $k_i$. The $t$ moving points can be approximated to total error $O_{\eta,r}(H^{1/(5r^2)})$ by a sum of exactly $t$ distinct orbit vertices. Indeed round each path point to an endpoint of its segment, then move each index by at most $t$ places if needed to obtain distinct indices in $[0,m_0)$. A greedy assignment works since each index neighborhood has at least $t$ sites for small $H$. The error is bounded by a fixed multiple of the jump bound.

## Packing blocks and restoring the original sites

Write $\kappa=1/(10r^2)$, $D=\lfloor\kappa L/h\rfloor$, and $K=hD$. The ball just obtained uses sites strictly within one block of length $D$ for small $H$. Its image under $M^D$ is an ellipsoid of volume equal to the ball volume times $e^{cK}$. Under this transformation the preceding approximation error becomes $O_{\eta,r}((1+K)^{t-1}e^K H^{1/(5r^2)})=o(1)$ by (2). Pack the ellipsoid with a maximal set of points at pairwise distance at least a fixed constant $A_0$ in the coordinate norm. The $A_0$-balls cover it, so there are $\gg_{\eta,r,A_0}e^{cK}$ points. Give every preimage one of its allowed translations, and retain the largest common-translation class, losing a factor at most $A^t$. Drop this common translation and approximate the remaining moving terms by exact-weight local words. All pairs of distinct chosen words then have transformed distances at least $A_0-o(1)$, and all untransformed word norms are bounded by a constant depending only on $\eta,r$.

Use this dictionary independently in all complete blocks of a lane of length $N=\lfloor n/q\rfloor$. At the last differing block with index $j$, apply $M^{-jD}M^D$ to the difference of the two complete readings. Its contribution from the last differing block has norm at least $A_0-o(1)$. The sum from earlier blocks has norm at most
```math
    C_{\eta,r}\left(1+\sum_{i\ge1}(1+iK)^{t-1}e^{-\eta iK}\right)
```
by (2), so a fixed sufficiently large $A_0$ gives injectivity. With $t\lfloor N/D\rfloor$ ones per word, the logarithm of the distinct lane readings is at least $Nhc-O_\eta(K+Nh/K)$. This counts the original real or complex simultaneous evaluations of polynomials at conjugates of $\alpha^q$, so the same words have distinct readings at $\alpha^q$ itself.

Use this construction at original sites $qj+i$, $0\le i<e$ and $0\le j<N$. The first $e$ powers of $\alpha$ are independent over $\mathbb Q(\alpha^q)$, so the lane choices decode independently. The total weight $s=et\lfloor N/D\rfloor$ is $(10r^3+o_\eta(1))nH/L$ for each fixed nonzero $r$. Since $Nh=nH+O(h)$ and $e$ is bounded, the log size is at least $eNhc-o_\eta(nH)=nH_\eta-o_\eta(nH)$. This proves (1).

Across the entire code, the union of used sites is contained in the first $m_0$ slots of each lane block. Its size is at most $e\lfloor N/D\rfloor m_0=O_\eta(n/L)$ since $e\le q$. Thus one can pad every word by the same fixed sites outside this union to obtain any weight from $s$ through $\lfloor n/2\rfloor$ without reducing the number of endpoints. Taking complements within all $n$ positions gives the corresponding upper-half weights. Under the stated concentration of expanding mass, apply this conclusion with each fixed $\eta$ and then let $\eta$ decrease to zero.

Suppose at most $R$ embeddings carry $H-o(H)$ in total for fixed $R$. For every fixed $\eta>0$, every selected embedding eventually belongs to the $R$ carrying $H-o(H)$. There are then at most $R$ selected embeddings, and the omitted mass is at most $R\eta H+o(H)$. Thus every prescribed layer with $\min(k,n-k)\ge(10R^3+1)nH/L$ captures the full limiting exponent $nH$, by the explicit weight coefficient and by letting $\eta\downarrow0$ after taking the limit. The native full-support upper bound follows by covering each conjugate-coordinate interval or disk of radius $n\max(1,|\sigma\alpha|)^{n-1}$ by fixed small coordinate cubes. Distinct algebraic integers have differences of absolute norm at least one, so each product cell contains at most one endpoint.

The argument counts words whose masks have the prescribed common size. It does not give the same decoding guarantee for their erasures. Controlling the directions with $\log|\sigma\alpha|=o(H)$ uniformly in their number and proving a degree-independent positive exponent per site remain open.
