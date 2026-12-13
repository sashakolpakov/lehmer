# Which multipliers decode every pair of period histograms?

Let $p$ be prime, $n=\lfloor\log_2p\rfloor$, $r=\lceil n/3\rceil$ and $w=n-2r-1$. Write $F$ for the two lists of counts of the selected sites of a length-$n$ binary word, modulo $r$ and modulo $r+1$. For a realizable value $f$, write $N_f$ for the number of words and evaluate them at $y\in\mathbb F_p^\times$ by $B(y)=\sum_{i<n}b_i y^i$. All logarithms without a subscript are natural.

At every sufficiently large prime and in each exact order $q>p^{1/3}$ dividing $p-1$, outside a **single** fraction
$$
 p^{-\kappa+o(1)},\qquad \kappa=0.02968108\ldots ,
$$
at least $(1-1/n)N_f$ words are uniquely identified by their endpoint **on every histogram $f$ simultaneously**. The histogram can depend on $y$. The earlier bound of $p^{-0.101919\ldots+o(1)}$ for the one prescribed Fibonacci histogram remains stronger for that specific histogram. [One prescribed histogram](counting-subset-sums-with-two-prescribed-histograms.md)

There is also a bound for the exceptional multipliers. For each fixed $\eta>0$, on **every** histogram of size $N_f\ge e^{\eta w}$, at every multiplier of order $q>p^{1/3}$ and every sufficiently large prime, each individual endpoint occurs among the $N_f$ words with relative frequency at most
$$
 \exp\!\left[-c_\eta n\left(\frac{\ln\ln n}{\ln n}\right)^3\right].
$$
A finite version below uses the actual number of positions giving independent subset sums at $y$. The positive exponential rate at every eligible multiplier and the original word length remains open.

## What fixing the two histograms does to each digit

The proof works at any $n=2r+1+w$ with $1\le w<r$. Let $P=(T^r-1)(T^{r+1}-1)$ and $L=P/(T-1)$. A fixed histogram has one common polynomial remainder $v_f$ modulo $L$ of degree less than $2r$. Each of its words is uniquely
$$
 B=v_f+eL+P\sum_{j=0}^{w-1}c_jT^j,\qquad e=b_{2r},\quad c_j=b_{2r+1+j}.
$$
This follows by subtracting the high coefficients, since $L$ is the least common multiple of the two period polynomials. The low digit at site $j<w$ equals $v_{f,j}-e+c_j$, because
$L=(T^{r+1}-1)(1+T+\cdots+T^{r-1})$. After fixing $e$, the low-digit restrictions are therefore pins or no restrictions on individual $c_j$. The middle digits are fixed integers minus $c_{j-1}+c_j$, with exterior bits zero. Requiring a middle digit to lie in $\{0,1\}$ either forbids exactly one of $00,11$, or pins the two bits. Endpoint and other fixed coefficients impose only individual pins or a feasibility condition.

Complement the odd-indexed $c_j$. Every remaining forbidden pair becomes one directed implication between adjacent transformed bits. Direct the path edges accordingly and take the induced partial order so that feasible strings are order ideals. Pins propagate to their required predecessors or successors. In a feasible system, the remaining optional vertices carry the induced order and their feasible strings are all its ideals. The full histogram is the disjoint union of its two possible values of $e$.

## Bounding the worst relative number of equal pairs

For $P(y)\ne0$ let $D_y(f)$ count the ordered pairs of distinct words with the same histogram $f$ and endpoint at $y$. We bound the sum over $y$ of $\max_f D_y(f)/N_f$. This permits a different maximizing histogram at every multiplier and avoids counting the histograms themselves.

First take two words with the same $e$ and write the signed difference of their free bits as $u$. Their polynomial difference is $P\sum u_jT^j$. Consecutive nonzero signs of $u$ within a run must alternate: otherwise both $00$ and $11$ would occur at the same edge. With the odd-bit complementation the pair differs between the constant zero and constant one fillings on each nonzero run. Fix the common digits off these runs. If the pair is feasible, then on a run of length $s$ there are at least $s+1$ legal fillings. Both constant fillings satisfy all boundary constraints, and adding successive vertices of a linear extension supplies that many distinct ideals. Different runs vary independently given the exterior. For this exterior and a specified signed $u$ there is only one ordered pair realizing it. Summing over exteriors and phases, the fraction of ordered pairs with this difference, normalized by $N_f$, is at most
$$
 \prod_{\text{nonzero runs of }u}\frac1{s+1}.
$$
Every nonzero signed polynomial here has at most $w-1$ roots. The generating function of the total bound by width is
$$
 \frac{1+B(z)}{1-z-zB(z)},\qquad B(z)=2\sum_{s\ge1}\frac{z^s}{s+1}.
$$
A run has two possible starting signs and is either terminal or followed by a zero. The other initial choice is a zero. The exponential growth bound is $\lambda_s=1/z_s$, where $1+z_s+2\ln(1-z_s)=0$ for $0<z_s<1$. In particular $\lambda_s=1.86539985\ldots$.

For opposite phases orient the pair from $e=0$ to $e=1$ and put $u_j=c_j^{(1)}-c_j^{(0)}$. The difference at the low coordinate $j$ is $-1+u_j$, so $u_j\in\{0,1\}$. At that coordinate the allowable high bits in the two phases are respectively free and fixed to one when $v_{f,j}=0$, or fixed to zero and free when $v_{f,j}=1$. These are the only possibilities if both phases occur. Thus a specified $u$ determines at most one such pair per histogram, even where $u_j=0$. Its difference polynomial is
$$
 L\left[1+(T-1)\sum_{j<w}u_jT^j\right].
$$
The bracket evaluates to one at $T=1$ and has degree at most $w$. For $P(y)\ne0$ only its roots can contribute.

We can bound the relative contribution of this pair more sharply than $2/N_f$. Consider a site $j$ internal to a constant run in $u$, so $1\le j\le w-2$. The four-site change $PT^j$ adds one on the two outer sites and subtracts one on the two middle sites. For a triple $111$ the two middle digits are both one in word zero and both zero in word one. The high digits are zero and one, respectively, and the low digit is common. A common low zero permits the positive change in word zero, and a common low one permits the negative change in word one. For a triple $000$ the two middle digits are zero in word zero and one in word one. The low digits are one and zero and the high digit is common. A common high one permits the negative change in word zero, and a common high zero permits the positive change in word one. This uses the coefficient $1-u_{i-1}-u_i$ at the middle site $r+i$ for $1\le i<w$.

Assign each internal center to its available word. Within either word all sets of pairwise nonadjacent assigned centers can be switched independently. Their four-site supports are disjoint, and different selections change different high bits. Let $I_0,I_1$ count these independent subsets. We have $N_f\ge I_0+I_1$. Any independent subset of the entire set of centers splits into an independent subset in each assigned set. A constant run of $s$ digits has $\max(s-2,0)$ internal centers and $F_s$ independent subsets, where $F_1=F_2=1$. Therefore both orientations of this cross-phase pair together contribute at most
$$
 \frac2{N_f}\le (I_0 I_1)^{-1/2}\le\prod_{\text{constant runs of }u}F_s^{-1/2}.
$$
The generating function of these total weights is $1+2R(z)/(1-R(z))$, with $R(z)=\sum_{s\ge1}z^s/\sqrt{F_s}$. The constant runs alternate values once the first digit is chosen. The exponential growth bound is $\lambda_c=1/z_c$ where $R(z_c)=1$; numerically $\lambda_c=1.88029203\ldots$. Both radii used here exceed $1/2$, since their respective denominators are positive there. The exponential estimates follow by evaluating the series at any smaller positive argument and then taking the limit. The Fibonacci tail is geometrically bounded, for example using $F_s\ge\phi^{s-2}$ and $\phi=(1+\sqrt5)/2$.

Combining the weighted root counts gives, uniformly in the prime,
$$
 \sum_{y:P(y)\ne0}\max_{f}\frac{D_y(f)}{N_f}
 \le w\,\max(\lambda_s,\lambda_c)^{w+o(w)} .
$$
The number of words failing unique decoding is at most the ordered collision count. At most $nw\max(\lambda_s,\lambda_c)^{w+o(w)}$ multipliers can therefore fail the stated simultaneous decoding test. For $w=n/3+O(1)$ divide by $\varphi(q)\ge q/(1+\log_2 q)$, obtaining $\kappa=(1-\log_2\max(\lambda_s,\lambda_c))/3$. The largest possible cutoff from this calculation concerns the weighted polynomial count; the exact fraction of exceptional multipliers may be smaller.

The same count allows an exponentially small decoding error. Fix $0<\gamma<\kappa$. One can discard at most a $p^{-\kappa+\gamma+o(1)}$ fraction of each indicated order and obtain an ambiguous fraction at most $p^{-\gamma}$ on **all** histograms. This follows by using $p^{-\gamma}$ in place of $1/n$ in the last counting step. It also works simultaneously on every consecutive segment of the original word and every pair of consecutive periods there with $n'=2r'+1+w'$, $0\le w'<r'$. Indeed $w'\le n/3$, there are only polynomially many choices, and translating the segment scales its endpoint by a nonzero power of $y$. The case $w'=0$ has no ambiguity when the two period factors are nonzero.

In particular, on every histogram of at most $p^\gamma$ words the endpoint determines the entire word exactly, since a single collision would make at least two words ambiguous. On each larger histogram, the conditional Shannon entropy of the word once its endpoint is supplied is at most $p^{-\gamma}n\ln 2$ nats. To see this, condition on the endpoint: a singleton has entropy zero and any other class has entropy at most $n\ln2$. The displayed bound is uniform even if the histogram and periods were selected after observing $y$.

## Conditional concentration at every multiplier

Let $b_w(y)$ be the maximum cardinality of a set of sites in $[0,w)$ whose binary subset sums are all different. For an integer $1\le a\le w$ set $T_a=\sum_{i<a}\binom wi$. For every realizable histogram at every $y$ with $P(y)\ne0$,
$$
 \max_x\Pr(B(y)=x\mid F=f)
 \le \frac{2T_a}{N_f}+2\,2^{-a b_w(y)/(2(2w-1))}.
$$
The input word is uniform in the histogram. In each phase the optional ideal is identified by its maximal elements. At most $T_a$ ideals have fewer than $a$ maximal elements. At every other word at least $a/2$ optional maximal elements have one common parity. Each one can individually be removed. Returning to the original bits, all these coordinates can be flipped. Given the other parity in the original description, the available digits on this parity are independent fair bits at all free sites because every original restriction is on one site or on two neighbors. The event that at least $a/2$ sites are available on this parity depends only on the revealed parity. We bound the mass there without further conditioning on the maximal elements.

If $A$ is a set of free sites, its intersections with the $2w-1$ translates of an independent set $D$ of size $b_w(y)$ have total size $|A|b_w(y)$. Some intersection therefore supplies at least $|A|b_w(y)/(2w-1)$ independent fair bits. Revealing all other bits bounds the conditional peak. Sum over the two possible choices of parity, then average the two phases according to their sizes. The few excluded ideals give the first term of the display.

For $N_f\ge e^{\eta w}$ take $a$ proportional to $w$ with sufficiently small coefficient depending on $\eta$. Then $T_a\le e^{\eta w/2}$ for large $w$. An every-prime dissociation estimate at width $w\asymp\ln p$ gives $b_w(y)\gg w(\ln\ln w/\ln w)^3$ when the order is at least $w$. This yields the asserted bound simultaneously on all the large histograms and even if a particular endpoint was selected after seeing $f$ and $y$. [Every-prime dissociation estimate and proof, equation (4)](../../solved-conjectures/research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#a-tail-estimate-from-a-dissociated-subset)

This gives a diagnostic at the original width. Fix $0<\eta<\ln\phi$. If even one histogram of size $e^{\eta w}$ or larger gives one endpoint conditional probability $p^{-o(1)}$ along a sequence of high-order multipliers, then $|S_n(y)|=p^{o(1)}$ on that sequence. Indeed the finite conditional estimate forces $b_w(y)=o(w)$. Splitting a dissociated set into consecutive blocks of at most $w$ sites and shifting each shows $b_n(y)\le\lceil n/w\rceil b_w(y)=o(n)$. Choose the lexicographically first word for each unrestricted endpoint. Any shattered set of sites for these words must be dissociated: otherwise an occurrence of the later of two equal restricted patterns can be replaced by the earlier one. The Sauer–Shelah inequality now bounds $|S_n(y)|$ by $\sum_{j\le b_n(y)}\binom nj=\exp(o(n))$. Conversely, if $|S_n(y)|=p^{o(1)}$, **each** nonempty histogram has an endpoint of conditional probability at least $1/|S_n(y)|$. Exponentially populated histograms exist by the explicit Fibonacci construction. Thus the conjectural fixed-exponent bound on the original sums is equivalent to a fixed positive conditional min-entropy rate on every exponentially populated histogram at every eligible multiplier of a density-one set of primes. The constants in the conditional statement may depend on the fixed $\eta$. [Finite-field criterion](https://arxiv.org/pdf/1810.13363#page=3) · [Fibonacci histogram](counting-subset-sums-with-two-prescribed-histograms.md)

Finite enumeration checked 577,344 binary words and 434,906 realizable histograms at all 15 pairs $2\le r\le6$, $1\le w<r$. It verified 36,440 within-phase relative multiplicity bounds, 10,167 opposite-phase pairs, the stronger product $4\prod F_s\le N_f^2$, and 23,906 independent switch selections in the opposite-phase test. The exponential rate in the worst case is still subject to the same open arithmetic problem as for ordinary binary subset sums. [Ordinary support and Lehmer's criterion](https://arxiv.org/pdf/1810.13363#page=3)
