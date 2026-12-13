# How many copies of one alphabet fit in a single ordinary power word

Let $\lambda>1$ be a Salem number, $d=\deg\lambda$, $u=d-2$ and $H=\ln\lambda<\ln2$. Write $S_n(\lambda)$ for the subset sums of $1,\lambda,\ldots,\lambda^{n-1}$. Suppose
```math
                    1\le r\le(\ln2)/H.
```
Give the original positions $r$ colors by their residues modulo $r$. For any prescribed nonzero $g_1,\ldots,g_{r-1}\in\mathbb Z[\lambda]$, put $g_r=1$. There is **one** alphabet $B$ and translations $a_1,\ldots,a_r$ such that color $i$ can realize every entry of $a_i+g_i B$. All colors can make their choices independently, inside the same ordinary binary word. With $h$ the absolute logarithmic height,
```math
 \ln|B|\ge nH-(r-1)u\ln(n+1)-d\sum_{i\lt r}h(g_i)-O_{\lambda,r}(1).         \tag{1}
```
In particular, for fixed weights every color can use an alphabet of exponential rate $H$. This reaches the largest possible number of disjoint colors at this rate. If all $r$ colors can realize alphabets of size $\exp[nH-o(n)]$, counting the available words on their disjoint sites gives $rH\le\ln2$. The proof also applies to a real Pisot unit with $1<\lambda<2$, taking $u=0$. For Salem numbers every positive power has the same degree as $\lambda$. Indeed $\lambda$ is the sole conjugate of modulus greater than one, so the number of conjugates with the same given expanding power is one. The result therefore includes primitive power fields without any splitting into independent field coordinates.

The construction transfers to every sufficiently large reducing prime $p$ at $n=\lfloor\log_2p\rfloor$. In particular for the reduction $x$ the ordinary set $S_n(x)$ contains a translate of
```math
                          g_1(x)B_p+\cdots+g_{r-1}(x)B_p+B_p,              \tag{2}
```
where $B_p$ is the projected alphabet and $|B_p|=|B|$. In (2), $g_i(x)$ denotes the reduction of $g_i$. One may specify the weights separately at each width. A total height $o(n)$ retains the full leading rate in (1). The statement chooses the alphabet after the weights have been specified.

## Aligning alphabets on disjoint positions

There is a finite counting inequality for any partition of any list in any field. Let $S_i$ be the subset-sum set on color $i$, and take nonzero weights $g_i$ with $g_r=1$. Map $\prod_i S_i$ to the list
```math
                   (s_1-g_1s_r,\ldots,s_{r-1}-g_{r-1}s_r).
```
There are at most $\prod_{i<r}|S_i-g_iS_r|$ possible lists. In each fiber the last coordinate uniquely specifies the whole tuple. A largest fiber yields a subset $B\subset S_r$ and translations satisfying $a_i+g_iB\subset S_i$, with $a_r=0$ and
```math
            |B|\ge\frac{\prod_{i=1}^r|S_i|}{\prod_{i\lt r}|S_i-g_i S_r|}.    \tag{3}
```
The proof only uses addition and the specified scalar maps. In particular it works directly over every prime field. Disjointness of the positions gives (2) once the sets in (3) are available. If $0\in B$ is convenient, translate $B$ by one of its elements and adjust the translations in all the colors.

For each color here the sites form a progression of stride $r$, with $k\ge\lfloor n/r\rfloor$ terms. Its endpoint set is a scale of the ordinary set at $v=\lambda^r\le2$. At $1<v\le2$ all consecutive gaps of the real $k$-step binary subset sums are at most one. Indeed, adding each new bit superposes two translated copies whose potential intervening gap is at most $v^j-(v^j-1)/(v-1)\le1$. Their span is $(v^k-1)/(v-1)$, so there are at least $1+(v^k-1)/(v-1)\ge v^k$ distinct endpoints. Thus every color has at least $\exp[nH-O_{\lambda,r}(1)]$ distinct endpoints. [Real gap bound for ordinary words](recovering-the-polynomial-of-ordinary-subset-sums-from-one-energy-annulus.md#a-family-with-vanishing-overlap-and-exponential-original-support)

In the archimedean embedding of $K=\mathbb Q(\lambda)$, put $W_\sigma=\sum_{j<n}|\sigma\lambda|^j$. One has $\prod_\sigma W_\sigma\le C_\lambda e^{nH}(n+1)^u$, counting a complex pair twice. Every conjugate of an element of $S_i-g_iS_r$ has modulus at most $2W_\sigma\max(1,|\sigma g_i|)$. Count lattice points of $\mathbb Z[\lambda]$ by adding a fixed fundamental cell. Since the radii are at least one, enlarging the box multiplies its volume by at most a field-dependent constant. Thus
```math
                   |S_i-g_iS_r|\le C_\lambda e^{nH}(n+1)^u e^{d h(g_i)}.
```
Here the heights have no denominator contribution because the weights are integral. Multiplication of these $r-1$ bounds and (3) give (1). The same box with weights one gives $|S_n(\lambda)|\le C_\lambda e^{nH}(n+1)^u$. For the transfer, every nonzero difference of two ordinary words has nonzero integral norm with absolute value at most $n^d e^{(n-1)H}<p$ for all sufficiently large reducing primes. Consequently all distinct native endpoints stay distinct, including those in $B$. The native identities realizing (2) reduce directly. [Native support and transfer bounds](how-many-fair-bits-a-tiling-of-the-original-power-word-needs.md#the-character-integral-on-a-prescribed-tiling)

## Many simultaneous dilations inside the same word

Fix the weights and translate the alphabet to a set $B'$ containing zero. Inside one translate of $S_n(x)$ one can realize $B'+tB'$ for **every** $t=\sum_{i\in I}g_i(x)$ with $`I\subseteq\{1,\ldots,r-1\}`$. Indeed use the last color for the first free letter, place the second free letter in each selected color, and zero in each remaining color. The translation is the same for all these tests. At every sufficiently large reducing prime the growth satisfies
```math
           \frac{|B'+tB'|}{|B'|}\le C_{\lambda,r,g}(n+1)^{ru}             \tag{4}
```
simultaneously. For instance $g_i=2^{i-1}$ gives **every integer** $0\le t<2^{r-1}$ with this one alphabet. Using $g_i=\lambda^{Li}$ with $L$ fixed and $\lambda^L\ge2$ instead gives $2^{r-1}$ distinct sums of powers as slopes. They are distinct already at the expanding real embedding by highest-term domination and remain distinct at every sufficiently large reducing prime. With all $g_i=1$, the translate of $rB'$ in the original word contains an arithmetic progression of length $r+1$ in each direction $`b\in B'\setminus\{0\}`$, based at the same point.

Thus even permitting all these bounded coefficients and disjoint original positions can leave expansion polynomial in the width on a single set of full exponential rate. The number of simultaneously realizable colors reflects $H$ itself. For fixed $\lambda$ these bounds give no uniform positive lower bound for $H$ as the Salem number varies.

## A four-color certificate at the 6144-bit prime

Take the RFC 3526 group 17 prime and any root $x$ of the degree-ten Lehmer polynomial there. The modular root check in particular gives two such roots that are squares in the field. Here $n=6143$ and $r=4$. Using the ordinary powers of this degree-ten source itself, there is a common alphabet $B$ with
```math
               \log_2|B|>1167.94,\qquad
               a_1+B\subset S_1,\quad a_2+2B\subset S_2,\quad
               a_3+4B\subset S_3,\quad B\subset S_4 .
```
Thus all eight sets $B'+tB'$ for $t=0,\ldots,7$ fit into the same translate of this ordinary binary sumset. [RFC prime and root certificate](verify_rfc6144_lehmer_radical.py) · [Finite common-alphabet verifier](verify_rfc6144_common_binary_alphabet.py)

For the numerical bounds write $\lambda=1.176280818259917\ldots$ and index colors by $0\le j<4$. Their widths $k_j$ are $1536,1536,1536,1535$. Since $\lambda^4<2$, the four lower bounds on cardinalities are $1+(\lambda^{4k_j}-1)/(\lambda^4-1)$. For $j<3$, take $g=2^j$ and define
```math
 V_i(s)=\sum_{\ell\lt k_i}s^{4\ell+i},\qquad
 L_j(s)=V_j(s)+gV_3(s)+\sum_{a<10}s^a ,
```
where both sums start at zero. Center the binary cube of each color by subtracting half its sum of generators. Its difference with the scaled last cube then lies in real intervals or complex disks of diameter at most $V_j(s)+gV_3(s)$, where $s=|\sigma\lambda|$. The centered fundamental cell of $\mathbb Z[\lambda]$ adds at most the last term in $L_j(s)$ to that diameter. This power-basis lattice has covolume $2^{-4}\sqrt{1332031009}$, with the discriminant computed by the resultant of the polynomial and its derivative. The two real places and four complex places give
```math
 |S_j-gS_3|\le \frac{(\pi/2)^4}{\sqrt{1332031009}}\,
    L_j(\lambda)L_j(\lambda^{-1})L_j(1)^8 .
```
The three upper bounds have base-two logarithms below $1523.433,1528.888,1535.814$, respectively. Using the full interval values in (3) gives the claimed $1167.94$. Since $6143^{10}\lambda^{6142}<2^{6143}$, the original binary endpoints transfer to the field exactly.

## Other signatures and random colorings

For a fixed nontorsion algebraic unit $y$ of any signature write $H=\ln M(y)$ and let $u$ count the unit-circle conjugates with multiplicity. Color each of the $n$ sites independently and uniformly in $r$ colors. For each fixed color $i$, let $\rho_i$ be the collision probability of the fair binary word on its assigned sites. Write $e^{i\theta_j}=\chi(y^j)$ on the character torus of $\mathbb Z[y]$. Averaging over assignments and taking the native Haar integral gives
```math
 \mathbb E\rho_i
   =\int\prod_{j\lt n}\left[1-\frac{1-\cos\theta_j}{2r}\right]d\chi
   \le \int\exp\!\left[-\frac1{2r}\sum_{j\lt n}(1-\cos\theta_j)\right]d\chi.
```
For $0<H<\ln2$ the native pressure bound gives $\limsup n^{-1}\ln\mathbb E\rho_i\le-H+CH e^{-c/(rH)}$ with absolute constants. For any fixed $\epsilon>0$, with probability at least $1-r\exp[-\epsilon n+o(n)]$ simultaneously all $r$ sets have $\ln |S_i|\ge n(H-CH e^{-c/(rH)}-\epsilon)$, by Markov and $|S_i|\ge1/\rho_i$. The same box bound and (3) therefore give a choice of colors and a common translated alphabet with
```math
 \ln |B|\ge nH(1-Cr e^{-c/(rH)})-d\sum_{i\lt r}h(g_i)-o_{y,r}(n).          \tag{5}
```
For (5) alone one can simultaneously enforce $\rho_i\le2r\mathbb E\rho_i$ by a union bound. Thus the $o(n)$ term in (5) also works for width-dependent integral weights. In particular, as $H$ decreases to zero, all $r$ up to $c'/(H\ln(1/H))$ retain rate $(1-o(1))H$ when $c'$ is a sufficiently small absolute constant and the total height is $o(n)$. Each width limit is taken at a fixed source first. [Native pressure bound, equation (6)](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#a-relative-error-bound-independent-of-the-degree)
