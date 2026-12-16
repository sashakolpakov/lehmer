# Four shifted-product rounds from below square-root support

Let $B_0\subset\mathbb F_p$ contain zero and let $B_{j+1}=B_j(1+B_j)$. Write $N_j=|B_j|$. For some absolute $C$ and all sufficiently large odd primes, $N_0\ge C p^{15/32}$ gives $B_4=\mathbb F_p$. In particular four rounds suffice at **every** individual mark with square-root support, including an arbitrarily large subpower loss in that support. The result applies to the ordinary binary subset sums of $1,x,\ldots,x^{n-1}$ with $n=\lceil\log_2p\rceil$. No order condition is needed for the four-round implication.

## Two consecutive sizes in one incidence bound

Write $N=N_j$, $M=N_{j+1}$ and $D=N_{j+2}$. When $N$ is sufficiently large and $N^2 M\le p^2$, one has
~~~math
                         D\gg N\sqrt M.                              \tag{1}
~~~
In the more general version, take $N$ points from $B_j$ in a set $U$ and any $M$ points from $B_{j+1}$ in a set $V$. Assume $N\le D$. In $U\times B_{j+2}$ use the lines
~~~math
               z=a(1+b(1+t)),\qquad a\in V\setminus\{0\},
                         \quad b\in U\setminus\{0\}.
~~~
Each contains $N$ points since $b(1+t)\in B_{j+1}$. Both parameters are recoverable from slope $ab$ and intercept $a+ab$. Thus the number $L$ of distinct lines is comparable to $NM$ when $N,M\ge2$. If $ND^2>L^3$, then $D>L^{3/2}/\sqrt N\gg N M^{3/2}$. Otherwise the Cartesian incidence theorem gives $NL\ll N^{3/4}D^{1/2}L^{3/4}+L$, using $NL\le N^2M\le p^2$. Absorbing the last term proves (1). The two-step estimate uses the outer coefficient from the larger set. [Stevens and de Zeeuw, Theorem 4](https://arxiv.org/pdf/1609.06284#page=3)

The same incidence theorem gives $|U(1+U)|\gg |U|^{6/5}$ for $|U|\le p^{5/8}$. Take $N=\lfloor C p^{15/32}\rfloor$ original points and $M$ of order $N^{6/5}$ available first-round points, with a sufficiently small implied constant. Then $N^2M\ll p^{3/2}$ for fixed $C$. Formula (1) gives $N_2\gg N^{8/5}$. With $C$ sufficiently large this exceeds $2p^{3/4}$. For any $B$ of size $T>2p^{3/4}$ two more rounds cover every $t\ne0$ via
~~~math
                    a(1+b)(1+c(1+e))=t,\qquad a,b,c,e\in B .
~~~
Indeed $[t/(1+b)]a^{-1}-c(1+e)=1$ counts incidences between the points $(a^{-1},1+e)$ and lines with coefficients $(t/(1+b),-c)$, omitting $a=0$ and $b=-1$. The point and line counts $P,L'$ both lie between $T(T-1)$ and $T^2$. The count is $PL'/p+O(\sqrt{pPL'})$ with error constant one, giving positive incidence. Zero stays present throughout. [One-round shifted products, Corollary 10](https://arxiv.org/pdf/1609.06284#page=12) · [Two-round incidence estimate](how-many-shifted-products-of-ordinary-subset-sums-reach-one-half.md#from-a-large-starting-set-to-coverage-at-every-prime)

More quantitatively, if $N_0\ge p^{1/2-o(1)}$, take a subset of size $p^{1/2-o(1)}$ at most $\sqrt p$. The proof gives $N_2\ge p^{4/5-o(1)}$. Choose $a,b,c,e$ independently and uniformly from $B_2$, with $a=0$ and $b=-1$ excluded in their respective choices. Then for **each** $t\ne0$ the probability of the displayed output is
~~~math
                      p^{-1}\left(1+O(p^{-1/10+o(1)})\right).
~~~
The experiment samples distinct intermediate set elements. Indeed its denominator is exactly $PL'$, independent of the target, so the relative error is at most $p^{3/2}/(T(T-1))$. This includes the rational target $-1/2$.

## Time to reach the whole field from small support

Let $\lambda=(1+\sqrt{17})/4$, the positive root of $\lambda^2=1+\lambda/2$. If $Y=N_0$ tends to infinity with $p$, the first full round $d$ satisfies at every sufficiently large prime
~~~math
               d\le \frac{\log(\log p/\log Y)}{\log\lambda}+O(1).    \tag{2}
~~~
Indeed up to the first size at least $Cp^{15/32}$, both input sizes in (1) satisfy its characteristic condition. Set $y_i=\log N_i$. For an absolute $c\ge0$ the recurrence is $y_{i+2}\ge y_i+y_{i+1}/2-c$. Subtract $2c$ from each $y_i$. Since $B_0\subset B_1$, the resulting sequence is bounded below by $(y_0-2c)\lambda^{i-1}$ up to and including the first crossing. The crossing must occur by the bound in (2) or this lower bound would exceed the threshold. Four further rounds finish. This improves the previous coefficient $1/\log(11/9)$ in the slow regime. The density-one lower bound for hitting one prescribed half still has coefficient $1/\log2$. [Counting obstruction for one target](how-many-shifted-products-of-ordinary-subset-sums-reach-one-half.md#why-even-the-one-target-takes-time)

## Which individual generators remain

For the following statements $r$ is the multiplicative order of $x$ and eligible means $r\ge n$. On a set of primes of relative density one, the following hold.

* At every eligible order $r\le p^{1/2+\eta(p)}$, **every** multiplier has four-round coverage and the pointwise estimate above. Here $\eta(p)\ge0$ is any prescribed function tending to zero and the prime set may depend on it. The individual square-root estimate compares the fair collision probability to its value at a primitive complex $r$th root, with additional probability $p^{-1/2+o(1)}$. On the same density-one set every eligible $r$ has $\varphi(r)>n$, so all width-$\lfloor\log_2 p\rfloor$ words give distinct native values. Cauchy–Schwarz gives $N_0\ge p^{1/2-o(1)}$. [Individual comparison (2)](../2026-12-11/a-square-root-bound-for-ordinary-binary-subset-sums-below-square-root-order.md#comparing-a-single-reading-with-a-complex-root-of-unity) · [Totient estimate at eligible orders](the-typical-binary-collision-exponent-at-every-exact-order.md#the-first-moment-within-one-order)
* Across **all** eligible orders, the total number of multipliers failing four-round coverage at one such prime is $p^{o(1)}$. Indeed every unlabelled multiplier in the exact-order second moment has fair collision probability at most $p^{-7/8}+O((\log p)/\sqrt p)+2^{-n}$. Only the roots of a single dyadic catalogue of $p^{o(1)}$ degree-at-most-$n$ bounded-measure polynomials remain. Taking any fixed $\epsilon>0$, fewer than $\varphi(r)^\epsilon$ generators of each eligible order can fail, eventually on the same set of primes: below square-root order there are none, and above it $\varphi(r)\ge r/(1+\log_2 r)$. [Unlabelled second moment and catalogue](the-typical-binary-collision-exponent-at-every-exact-order.md#a-second-moment-independent-of-order)
* Fewer than $\varphi(r)^{4/5}$ generators at each eligible order can fail in **three** rounds, or fewer than $\varphi(r)^{1/2}$ when $r>\sqrt p$. Indeed an initial size at least $p^{5/8}\log p$ gives first-round size $\gg p^{3/4}(\log p)^2$ by the large-set bound $\gg\min(\sqrt{pN},N^2/\sqrt p)$ applied to a subset of this size. Two more rounds finish. Apply the arbitrary-subset exact-order theorem with $\eta(p)=\log\log p/\log p$ and respectively $\lambda=4/5$ and $1/2$ there, since $2/(4-4/5)=1/2+(1/2)/4=5/8$. [Exact-order arbitrary-subset bound](the-typical-binary-collision-exponent-at-every-exact-order.md) · [Large-set shifted products](https://arxiv.org/pdf/0811.4206#page=2)

The catalogue may still contain multipliers of arbitrarily small positive growth exponent. The four-round result leaves open a depth bound uniform over those generators.

## A pointwise lower bound with sixteen independent fair words

Let $W$ be the endpoint of independent fair bits on the $n$ original sites and put $K=1/\Pr(W=W')$ for an independent copy. At each vertex of a binary tree use the operation $(u,v)\mapsto u(1+v)$. With all sixteen leaves sampled independently from $W$, the depth-four output $Z$ satisfies, for absolute constants $C,c>0$,
~~~math
        K\ge C p^{15/32}
          \quad\Longrightarrow\quad
        \Pr(Z=t)\ge c/p\qquad\text{for every }t\in\mathbb F_p .       \tag{3}
~~~
Consequently all the density-one prime conclusions above based on a square-root collision estimate give this bound for the actual fair-bit experiment. The nonzero-target assertion in (3) holds for any input law of this inverse collision probability. The assertion at zero for binary words uses the empty word.

Here are the required estimates for nonuniform inputs. A probability of maximum atom at most $1/N$, with $N$ integral, is a convex combination of uniform laws on sets of exactly $N$ elements. Indeed the vertices of the polytope $0\le w_i\le1/N$, $\sum_i w_i=1$ have all coordinates zero or $1/N$: two fractional coordinates can be perturbed in opposite directions, and a single fractional coordinate is incompatible with the sum. Use the convex decomposition independently for each sample. Also, if no set of fewer than $D_0$ values can carry mass at least $1-\eta$, deleting the atoms of mass greater than $1/D_0$ leaves at least $\eta$ mass and yields a normalized law with maximum atom at most $1/(\eta D_0)$.

Trim the original law by deleting atoms greater than $2/K$. At most half its mass is deleted by the collision bound. Its normalized restriction $\mu$ has maximum atom at most $4/K$. Set $N=\lfloor\min(K/4,\sqrt p)\rfloor$. Let $\nu$ be the law of $a(1+b)$ with $a,b$ independent of law $\mu$. We claim that every set $D$ carrying at least $3/4$ of $\nu$ has size $|D|\gg N^{6/5}$. For independent $a,b,w$ of law $\mu$ the two values $a(1+w)$ and $(1+b)w$ are both in $D$ with probability at least $1/2$. Ignoring $a=0$ and $b=-1$ costs at most $2/N$. For any fixed three size-$N$ sets in the mixture, qualifying triples give distinct incidences in $D\times D$ with the lines $z=(1+b)t/a-(1+b)$. The slope and intercept recover $a,b$, and the first point coordinate recovers $w$. If $|D|\le N^{6/5}$ and $N$ is large, the Cartesian size conditions hold for these $L\asymp N^2$ lines since $|D|L\ll N^{16/5}\le p^{8/5}$ and $|D|\le L$. The incidence upper bound $O(|D|^{5/4}N^{3/2}+N^2)$ holds for each mixture choice. Averaging and dividing by $N^3$ proves the claim. The trimming observation gives a normalized sublaw $\nu_1$ of absolute positive retained mass with maximum atom at most $1/M$, where $M\asymp N^{6/5}$ with a sufficiently small absolute constant.

For the next output use the law of $a(1+b(1+w))$ with independent inputs of respective laws $\nu_1,\mu,\mu$. Every set $D$ carrying half this law has $|D|\gg N\sqrt M$. In fact, on each mixture choice the lines parametrized by $a,b\ne0$ are those in (1), and their points belong to $U\times D$, where $U$ is the $N$-point set for $w$. Degenerate parameters cost at most $1/N+1/M$. We can enlarge $D$ to have at least $N$ elements and take $|D|\le N\sqrt M$, since $M\to\infty$ and a larger set already suffices. The Cartesian size conditions hold at that size, since $N^2M\ll p^2$ and $N|D|^2\le N^3 M\ll L^3$. Consequently the probability is at most $O((N^{3/4}|D|^{1/2}(NM)^{3/4}+NM)/(N^2M))$ plus the degenerate probability, uniformly across mixture choices. This proves the lower bound on $|D|$ and permits a further trimming. The **original** second-round law therefore dominates a positive absolute multiple of a probability of maximum atom at most $1/T$, where $T\gg N^{8/5}$ is integral. Indeed the first restriction of the input retained at least half its mass, each subsequent restriction retained at least a quarter, and the second-round expression uses only four original leaves.

Finally take four independent copies of this last bounded-atom law. Conditional on the four uniform mixture sets, each of size $T$, the preceding point-line variance argument gives probability at least $(1-O(1/T+p^{3/2}/T^2))/p$ at every nonzero $t$. The points and lines may use four different sets; their cardinalities are still between $T(T-1)$ and $T^2$. A sufficiently large $C$ in (3) makes this lower bound at least $1/(2p)$. The four retained subprobabilities cost only an absolute factor. In the fair-word case the far-left leaf is the empty word with probability $2^{-n}>1/(2p)$, and its zero propagates to the root. This proves (3).

The same pointwise lower bound needs only **three rounds** if $K\ge C p^{5/8}$, or **two** if $K\ge C p^{3/4}$. For three rounds take $N=\lfloor K/4\rfloor$ in the original trimming and first-round mixture. In the first-round $D\times D$ argument the point-line variance bound gives
~~~math
              N^3\ll |D|^2 N^2/p+\sqrt p\,|D| N .
~~~
Thus every set carrying three quarters of that round's probability has size at least a constant times $\min(\sqrt{pN},N^2/\sqrt p)$. For $K\ge C p^{5/8}$ the trimmed law has atom cap $1/T$ with $T$ as large a fixed multiple of $p^{3/4}$ as needed. The last two rounds proceed as before. For $K\ge C p^{3/4}$ the initial trimming alone attains that cap. In particular any independent preliminary choice of multiplier whose inverse fair collision probability exceeds $C p^{5/8}$ with probability $1-o(1)$ gives the same absolute pointwise lower bound after eight fair words at that multiplier.
