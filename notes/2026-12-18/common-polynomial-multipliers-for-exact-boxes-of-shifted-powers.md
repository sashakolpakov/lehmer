# Common polynomial multipliers for exact boxes of shifted powers

The [integer prescription theorem](exact-integer-digits-on-all-but-a-fixed-small-set-of-powers.md) gives arbitrary digits on most powers, with corrections on the remaining powers depending on the requested digits. Here one may prescribe an entire box on a shorter set of powers, multiplied by **one fixed nonzero scalar**. The scalar is the reading of a sparse signed polynomial. Its support may be confined to any sufficiently large prescribed set. Once the scalar is chosen there are no further corrections.

The construction uses the fact that translating a set of outside sites by $t$ multiplies every reading by $x^t$. A stationary random set of sites allows disjoint translations without requiring an entropy bound for powers of $x^r$.

## Exact displacements

Use the [sequence with injective middle digits](approximating-a-growing-integer-box-by-common-binary-changes.md#a-growing-box-with-distinct-readings) that exists if uniform exponential growth of ordinary binary sums fails. Thus $m=\lceil\log_2p\rceil=k^2$, $N=k\lceil\log_2 k\rceil^2$, and $b=h_N/N\to0$, where $h_N$ is the entropy in nats of an ordinary fair binary sum on $N$ consecutive powers of $x$ modulo $p$. In particular $b\ge k\ln 2/N$. Use the two outside intervals

~~~math
       L=[-N-k,-k),\qquad B=[2k,2k+N).
~~~

A common displacement of a starting pair of binary words means an increase of both readings by that amount using new binary words on the same intervals. Each request starts from the original pair.

Fix positive integers $R$ and nonempty sets $T\subseteq[0,k)$ of integer shifts. Write $r=|T|$, $a=\max T$, $d=k-a$, and $D=|T-T|$. Thus $r\le D\le r^2$. Identify a binary row of length $d$ with its polynomial in $X$, with exponents from $0$ through $d-1$.

**Theorem.** There exist starting words and a nonempty family $F$ of such rows with

~~~math
       d\ln 2-\ln|F|\le C D R^2 k b                                      \tag{1}
~~~

for an absolute $C$, such that every value

~~~math
       \boxed{\displaystyle
           \sum_{t\in T} x^t \sum_{j=1}^R P_{tj}(x),
                    \qquad P_{tj}\in F-F }                                \tag{2}
~~~

is a common displacement. The choices of polynomials are unrestricted and independent of each other. Here $F-F$ uses integer subtraction of coefficients. For independent uniform starting words the expected **least** possible deficit in (1) among families satisfying (2) is at most $C r^2 R^2 k b$.

In particular take any $s\le d$ with $D R^2 kb=o(s)$. There is **one** choice of starting words such that, for **every** $s$-element set $U\subseteq[0,d)$, at least $2^{s-o(s)}$ different nonzero signed polynomials $P$ supported in $U$ each give the entire box

~~~math
               P(x)\sum_{t\in T} c_t x^t,\qquad
                         c_t\in[-R,R]\cap\mathbb Z .                       \tag{3}
~~~

One can take a $P$ with at most

~~~math
             O\left(\frac{D R^2 kb}{\ln(s/(D R^2 kb))}\right)               \tag{4}
~~~

nonzero coefficients. For uniform random starting words the conclusion about the number of polynomials holds with probability tending to one if $r^2 R^2 kb=o(s)$.

For instance $T=[0,r)$ gives $D=2r-1$. Thus $rR^2 b\to0$ suffices for (3) with a common multiplier supported on $o(k)$ sites. Each box in (3) has exactly $(2R+1)^r$ distinct displacements. Indeed the polynomial $P$ has nonzero reading and the digit box on $T$ is injective by the cited norm estimate, since $rRb\to0$. Even in (2) two different resulting integer coefficient vectors give distinct readings in this range.

## A stationary mask admitting disjoint translations

Give every integer an independent uniform priority in $(0,1)$. Keep a site $i$ as a center if it has the least priority on $i+(T-T)$. Its probability of retention is $1/D$. Two different centers $i,i'$ cannot have $i+t=i'+t'$ for $t,t'\in T$, since they would each have had to beat the other. Give each center independently one of $2R$ colors with equal probabilities, numbered in $R$ pairs. For one color its stationary mask has density

~~~math
                          u=1/(2RD).
~~~

Restrict the centers to $L'=[-N-k,-k-a)$ and $B'=[2k,2k+N-a)$, both of length $n=N-a$. Every translate by $t\in T$ stays in its corresponding outside interval. Give the centers in these two intervals independent fair starting bits, conditional on the masks.

For one color consider the entropy increase upon adding to its left reading the independent uniform binary sum on $[0,d)$. Its expectation over the mask is at most $8kb/u$ for all sufficiently large $k$. The same holds on the right.

Here are details accounting for dependencies in the mask. Let $H_l$ be the expected entropy at a fixed mask of this color on an interval of length $l$, with independent fair bits. Stationarity and invertibility of $x$ make this independent of location. The increments decrease, by comparing the gain of the last bit when one adds another site on the left. For any fixed mask, a retained last bit contributes its mutual information with the sum, which cannot increase under independent additive noise. Consequently $H_n\le h_N$ and

~~~math
                H_{n+4k}-H_n \le 4k h_N/n \le 8kb .
~~~

The distance from either outside interval of centers to the middle is at least $k+a+1>2a$. Hence the restrictions of the stationary mask to each outside interval and to the middle use disjoint priorities and color variables, so they are independent.

For each fixed outside mask, the expected gain from adding the masked middle is at least $u$ times the gain from adding the whole middle. Expose those middle sites in order. Each has probability $u$ of inclusion and, when included, gives at least its gain in the presence of all previous middle sites. Independence between the middle sites is unnecessary. Filling the gap with the same stationary mask can only increase entropy, and the resulting interval has length at most $n+4k$. The preceding increment bound proves the claim.

## One family for every translated request

Use a **single** uniform binary row $V$ of length $d$, independent of all outside bits and masks. In each first color of a pair take the auxiliary row $V$, and in the second its bitwise complement. For each color record the two readings of its outside centers with its auxiliary reading added to both. One may also record on each side the floor of the base-two logarithm of the representation count of the original center reading on that mask.

Let $F$ be the rows $w$ that could replace $V$ while keeping all these observations fixed, allowing fresh binary bits on the outside centers. Write $\mathcal M$ for the masks and $Y$ for the observations. As in the [paired color argument](exact-integer-digits-on-all-but-a-fixed-small-set-of-powers.md#from-paired-colors-to-differences),

~~~math
   \mathbb E(d\ln2-\ln|F|)
        \le I(V;Y\mid\mathcal M)
        \le 2R\big(16kb/u+2\ln(N+1)\big).
~~~

Indeed a posterior law has entropy at most the logarithm of its support size. Given $V$ and the masks, all side and color observations are independent. Their separate information bounds therefore add. For each side the entropy increase just proved bounds the cost before the count label, which has at most $N+1$ values. Since $\ln(N+1)=o(kb)$ this proves the existence bound (1).

Copy the starting bit at each center $i$ to **every** $i+t$ for $t\in T$. All copies are on distinct sites. Fill unused positions arbitrarily and leave them unchanged. In pair $j$ for the translate $t$ use the replacement by $w\in F$ for the first color and by the complement of $w'\in F$ for the second. At center positions the two changes add to

~~~math
             (V-w)(x)+(w'-V)(x)=(w'-w)(x).
~~~

Translated copies therefore give $x^t(w'-w)(x)$, preserving both local labels on each translated color. As all translated colors are disjoint, this proves (2).

## Independent starting words

For this version color all the sites of the original outside intervals independently with $2rR$ equally likely colors, a pair per $(t,j)$. Use the same single auxiliary row $V$ and its complement for all pairs, now adding their readings multiplied by $x^t$ in the corresponding colors. The auxiliary sites lie in $[0,k)$. The entropy estimate for a single color applies with $u=1/(2rR)$, since the mask is independent between sites and each shifted middle interval lies within distance $2k$ of either outside block including its own length. Thus

~~~math
     \mathbb E(d\ln2-\ln|F|)
          \le 2rR\big(16kb/u+2\ln(N+1)\big).
~~~

Taking the best family at each starting pair only improves this bound. The same two replacements in each pair give (2) directly, without any copying of starting bits.

## Localizing and sparsifying the multiplier

Write $E=d\ln2-\ln|F|$. Given $U$, fix the coordinates outside it to values with a largest fiber $G$. Thus $|G|\ge 2^s e^{-E}$. Subtracting a fixed element of $G$ from all others gives at least $2^s e^{-E}-1$ nonzero polynomials supported on $U$. For any one of them use $|c_t|$ copies with the appropriate sign in (2), taking zero for unused copies. This proves (3). For random starting words use Markov's inequality to get $E=o(s)$ with high probability. The choice of $U$ is made after fixing $F$, so no union bound is needed.

For (4) put $A=CDR^2kb$ with $C$ as in (1). Since $A=o(s)$ and $A\ge kb$ for $C\ge1$, one has $A/\ln(s/A)\to\infty$. Put $h=\lceil 2A/\ln(s/A)\rceil$. For sufficiently large $k$,

~~~math
       \ln\binom{s}{h}\ge h\ln(s/h)>A .
~~~

The Hamming balls of radius $h$ around $G$ cannot be disjoint in the $s$-cube since $|G|\ge 2^s e^{-A}$. The difference of two centers at distance at most $2h$ proves (4).

The remaining limitation is the multiplier. Near-full entropy alone does not force $F-F$ to contain a monomial. For example a level set of the Hamming weight can have logarithmic deficit and all its differences vanish at $1$. To realize unscaled powers from these particular binary starts one needs more than the size estimate (1), or an argument that combines the available multipliers.
