# The Abel average as the largest eigenvalue of an induced Cayley graph

## The finite graph

Let $p$ be an $n$-bit prime and let $x$ have multiplicative order at least $n$ modulo $p$. Write $|v|_p$ for distance to zero in integer units. Put

~~~math
   \mathcal C=\left\{u:16\sum_{i=0}^{n-1}|ux^i|_p\le3np\right\},
   \qquad C=|\mathcal C|,\qquad B=\ln(p/C).
~~~

Use the graph on $\mathcal C$ with a loop at every vertex and adjacency matrix

~~~math
          K_{uv}={\bf1}_{\mathcal C}(u-v),\qquad u,v\in\mathcal C.
~~~

This is the subgraph induced by $\mathcal C$ in the additive Cayley graph with connection set $\mathcal C$. Equivalently $K/C$ describes the walk adding a uniform element of $\mathcal C$ and killed upon leaving $\mathcal C$. The matrix is symmetric since $\mathcal C=-\mathcal C$. Let $\lambda$ be its largest eigenvalue before normalization. The open estimate is

~~~math
    \boxed{\quad 0\lt B\le\delta n\quad\Longrightarrow\quad
                  \lambda/C\le(C/p)^\eta .\quad}                      \tag{1}
~~~

Here $\delta,\eta>0$ should be absolute, for all sufficiently large $n$ and all eligible primes and multipliers. This estimate is equivalent to uniform exponential growth of the binary subset sums of $1,x,\ldots,x^{n-1}$.

There is a quantitative connection with the [shifted differences and their Abel average](the-cost-of-each-shifted-difference-and-its-abel-average.md#a-finite-abel-and-ordinary-average). Use

~~~math
 \begin{aligned}
   D(h)&=\#\{u\in\mathcal C:(1-x^h)u\in\mathcal C\},\qquad
        F(h)=\ln(C/D(h)),
   \\ t&=\lceil n^{2/3}\rceil,\quad \rho=1-1/t,\quad
        \mathcal A=(1-\rho)\sum_{h=1}^n\rho^{h-1}F(h).
 \end{aligned}
~~~

The set counted by $D(h)$ consists of the $u\in\mathcal C$ passing a test on a specific difference $u-x^h u$. The eigenvalue uses the freedom to follow arbitrary edges for arbitrarily long times. We prove that these two costs agree up to an error smaller than the known gain.

With $m=\lceil n/4\rceil$, $Q=2^t$, set

~~~math
      V_j=\#\{u:Q^j|ux^i|_p\le p\ (0\le i\lt m)\},\qquad A=\ln(p/V_1).
~~~

Along every sequence with $n\to\infty$ and $A/n\to0$,

~~~math
     \boxed{\displaystyle
       \left|\ln(C/\lambda)-F(t)\right|
           +\left|\ln(C/\lambda)-\mathcal A\right|=o(B^2/n).}         \tag{2}
~~~

Consequently in this range

~~~math
            cB^2/n\le\ln(C/\lambda)\le A-B                           \tag{3}
~~~

eventually, with an absolute $c>0$. The finite implication (3) holds uniformly for sufficiently small $A/n$ and sufficiently large $n$ without a second prefix condition. The proof uses square arrays of independent words. Reading down columns tests one shifted difference, and reading across rows counts closed walks.

## The array and the error scale

Use the [parameters in the shift proof](the-cost-of-each-shifted-difference-and-its-abel-average.md#the-scales), including the unit $\theta$ reducing to $x$, its degree $d$, log Mahler measure $H$, $L=d\ln(2n)$, $G=\lceil20L/H\rceil$, $s=1/4$ and the rate $I$ of $`\phi(y)=1-4\|y\|`$ at $s$. We have

~~~math
   H\asymp B/n,\qquad H\gg(\ln(2n))^{-3},\qquad d\ll n^{1/3},\qquad
   B=nI+O(L),\qquad A=snH+d\ln Q+O(L).
~~~

Here and below we explain the extension of the shift estimates, originally stated with a second prefix condition. The [first prefix alone](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#why-the-prefix-gives-enough-precision) gives $H=o(1)$ and $d\ll n^{1/3}$. The [degree bound of Dobrowolski](https://arxiv.org/pdf/1211.3110#page=2) gives the displayed lower estimate for $H$. Equations (4), (5) and (8) of the prefix proof consequently give the other assertions displayed above. In particular $L/H^2\ll n^{1/3}(\ln(2n))^7$. The proofs of (7)–(11) in the shift note use the size conditions only to allow the couplings, to have $z\sim H$ for the maximizing tilt and to absorb the errors. Indeed $L=o(nH^3)$, $L/H^2=o(n^{3/5})$ and $tH+(n/t)L\ln(2n)=o(\min(nH^2,d\ln Q))$ still hold. These arguments therefore apply with just the first prefix.

Choose $q$ a power of two in $[n^{1/3}\ln n,2n^{1/3}\ln n)$, put $h=\lfloor n/q\rfloor$ and write $n=qh+r$, $0\le r<q$. Set

~~~math
             E=h\ln(2q)+qG.
~~~

In particular $E=o(nH)$ since $h\asymp n^{2/3}/\ln n$ and $G\ll n^{1/3}(\ln(2n))^4$. Also $HE\ll tH+qL=o(d\ln Q)$. We will obtain an error $O(HE)$ in the comparison with $F(h)$.

For a Haar character $Y$ of $\mathbb Z[\theta]$ in turns write $S(Y)=\sum_{i<h}\phi(Y(\theta^i))$. Take a column of $q$ independent Haar characters $Y_0,\ldots,Y_{q-1}$ with cyclic indices. At each row $j$ form two entries

~~~math
                 a_j=S(Y_j),\qquad b_j=S(Y_j-Y_{j+1}).
~~~

Both lie in $[-h,h]$. Write $P_{\rm col}(w)$ for the probability that the two column totals are both at least $sn+w$.

## Changing the cutoff on one column

For any fixed $M>0$,

~~~math
     -\ln P_{\rm col}(w)=\ln(p/D(h))+O_M(HE)
                    \qquad (|w|\le ME).                              \tag{4}
~~~

Indeed, couple a uniform prime word to the concatenation of the $q$ independent pieces of length $h$ using the [coupling estimate](a-single-prime-error-for-band-persistence-and-the-return-index.md#coupling-with-a-bounded-total-error). The error in the ordinary sum is $O(qG+r)$ and that in the difference sum is $O(qG+r+h)$, allowing the last comparison to use the first piece instead of a fresh piece. The total error bound is linear in the number of joins by the triangle inequality. Thus $D(h)/p$ lies between the probabilities for offsets $\pm M'E$ with $M'$ sufficiently large and at least $M$.

Here are details that compare those probabilities. On a successful column for the lower cutoff, consider each total below $sn+(M'+C_0)E$. Its deficit from $qh$ is at least $n/2$ eventually. By averaging over cyclic intervals of $\lceil C_1 E/q\rceil$ site indices in $[0,h)$, one such interval contains at least $C_1 E/2$ of this deficit summed over the rows. Choose one interval for each deficient total and take their union. Fix the choices by pigeonholing at a factor at most $(h+1)^2$, allowing an empty choice for a total with enough slack.

Split every row into independent pieces at the fixed endpoints by the same coupling. Replace the pieces on the chosen union in every row by fresh independent Haar words, and join each row again. The unconditional output law is still the product Haar law. Require the fresh pieces of length $l$ to start in the [embedding boxes](a-joint-mean-distance-test-at-a-shifted-difference.md#a-lower-bound-on-the-joint-probability) of half-widths $1/(100nd\max(1,|\sigma\theta|^{\max(l,d)}))$. This independent event costs $O(HE+qL)=O(HE)$ in negative log probability. The selected readings now equal $1-O(1/n)$ for both totals before the final join. Both endpoints of every selected difference have been replaced. All splitting and joining errors together cost $O(qG)$ in the totals. Choose $C_0$ large enough to absorb these errors and $C_1$ large enough to cover the full increase of the cutoff as well. The output then passes the higher cutoff. This proves (4), since $\ln(2n)=O(HE)$.

## Balancing the two scores by swaps

For two columns one can make their totals in both coordinates agree within $O(h)$ of their respective pairwise averages. Swap the Haar starts across the columns on at most two intervals of row indices. At any boundary of the swap the outgoing difference entry can change by at most $2h$, so it suffices to balance the pairs $(a_j,b_j)$ themselves, treated provisionally as fixed labels.

Here is a proof of the required two-coordinate bisection. Put the differences of the labels of the two columns on the intervals $[j,j+1)$ as a vector-valued step function. For $v=(v_1,v_2,v_3)$ on the unit sphere in $\mathbb R^3$, divide $[0,q)$ into three consecutive intervals of lengths $qv_i^2$. Add the three vector integrals with signs $`\mathop{\mathrm{sgn}}(v_i)`$. This continuous odd map to $\mathbb R^2$ vanishes somewhere. Otherwise normalizing to the circle gives an odd map on the equator, of odd winding number because a lifted angle increases by an odd multiple of $\pi$ after a half-turn. It also extends to the hemisphere, forcing winding number zero. Round the two cut positions to integers, incurring error $O(h)$. Swapping on the negative parts gives the assertion, including the possible cyclic boundary.

For a square array of $q$ columns, at level $i=0,\ldots,\log_2 q-1$ pair columns whose binary indices differ in bit $i$ only. Apply the preceding operation in each pair, recalculating the true difference scores before the next level. After level $i$ each column has both totals within $O((i+1)h)$ of their original averages on its group of $2^{i+1}$ columns. This follows by induction, since averaging the two previous errors does not increase their maximum. Thus the final totals differ from the original overall column averages by $O(h\ln(2q))$.

There are at most $\exp(O(q\ln^2(2q)))$ possible lists of swaps. This counts a bounded number of integer endpoints and signs per pair per level. For each fixed list the operation permutes the independent Haar points and preserves their product law. The count handles choices depending on the array.

## Matching row and column probabilities

Use a $q$ by $q$ array of independent Haar starts, with the two readings in each cell defined down its column as above. Couple each row independently to a uniform residue modulo $p$, comparing the first $qh$ positions of its prime word with the concatenation across the row. The two sums in row $j$ differ by at most $O(qG+r)$ from the sums of $\phi$ on the prime word of residue $u_j$ and that of $u_j-u_{j+1}$. This uses linearity for the difference word. With the final row followed by the first, the probability that every one of the $2q$ prime tests passes is exactly

~~~math
                 P_{\rm row}=\mathop{\mathrm{tr}}(K^q)/p^q .
~~~

On this event both overall column averages are at least $sn-O(qG+r)$. Apply the swaps and take a union over the lists. With $M$ a sufficiently large absolute constant,

~~~math
             P_{\rm row}\le e^{O(q\ln^2(2q))}P_{\rm col}(-ME)^q.      \tag{5}
~~~

For the opposite inequality, consider one column passing the higher cutoff $sn+ME$. Record the integer parts of its $2q$ entries. Fix one record with probability at least $P_{\rm col}(ME)\exp(-O(q\ln(2n)))$ of passing and having this record. Require all columns to satisfy this same event independently. Now rotate the columns vertically by $0,1,\ldots,q-1$ respectively. This fixed permutation preserves the Haar law and rotates the difference entries exactly by cyclicity. Every row sees each entry of the common record once, so both totals in every row are at least $sn+ME-q$. Coupling to the prime rows gives all tests if $M$ is sufficiently large. Consequently

~~~math
             P_{\rm row}\ge e^{-O(q^2\ln(2n))}P_{\rm col}(ME)^q.        \tag{6}
~~~

By (4)–(6), since $q\ln(2n)\ll qL\ll HE$,

~~~math
         \frac1q\ln\frac{p^q}{\mathop{\mathrm{tr}}(K^q)}
                         =B+F(h)+O(HE).                              \tag{7}
~~~

## Extracting the eigenvalue

Since $K$ is symmetric with nonnegative entries, every eigenvalue has absolute value at most $\lambda$ by taking absolute values in the Rayleigh quotient. For even $q$ we have

~~~math
        \lambda^q\le \mathop{\mathrm{tr}}(K^q)
               \le\lambda^{q-2}\mathop{\mathrm{tr}}(K^2)
               \le\lambda^{q-2}C^2 .
~~~

Thus the left side of (7) minus $B$ lies between $(1-2/q)\ln(C/\lambda)$ and $\ln(C/\lambda)$. We have $F(h)=O(nH)$ by the near-zero box on $2n$ positions. Since $nH/q=O(HE)$, we obtain

~~~math
              \ln(C/\lambda)=F(h)+O(HE).
~~~

The [rectangle comparison (9)](the-cost-of-each-shifted-difference-and-its-abel-average.md#cutting-two-rectangles-into-the-same-pieces) gives $|F(h)-F(t)|\ll tH+qL=O(HE)$. This proves (2) by the [Abel comparison (11)](the-cost-of-each-shifted-difference-and-its-abel-average.md#the-abelian-and-tauberian-comparison). The lower estimate of (3) follows at once. For the upper estimate use $F(t)\le n(sH-I)+o(d\ln Q)$ from that proof and $HE=o(d\ln Q)$.

Failure of uniform binary growth would give a sequence with $A/n\to0$, $B/A\to1$ and $\ln(V_1/V_2)=o(A)$ by the [prefix criterion](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#why-a-fixed-gain-suffices). Then (3) contradicts (1). In the other direction uniform growth gives $B\gg n$ by the [cosine estimate](a-joint-mean-distance-test-at-a-shifted-difference.md#why-the-critical-exponent-is-three-halves), giving (1) for small enough $\delta$.

## A statement using only triples

Let $T$ be the number of ordered pairs $u,v\in\mathcal C$ for which $u-v\in\mathcal C$. This is also the number of ordered zero-sum triples in $\mathcal C$. The constant vector and the second trace give

~~~math
               T/C\le\lambda\le\sqrt T,\qquad
        \ln(C/\lambda)\le\ln(C^2/T)\le 2\ln(C/\lambda).
~~~

Thus (1) can also be tested by a fixed power saving on the fraction $T/C^2$. In particular the one shifted-difference cost $F(t)$ determines this triple cost up to a factor of two and $o(B^2/n)$ in the prefix range. The proof does not give the missing fixed power.
