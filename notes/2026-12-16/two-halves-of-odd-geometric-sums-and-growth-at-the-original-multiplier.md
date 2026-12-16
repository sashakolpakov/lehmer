# Two halves of odd geometric sums and growth at the original multiplier

Let $n=\lceil\log_2p\rceil$ and let $S_m(x)$ be the ordinary subset sums of $1,x,\ldots,x^{m-1}$ in $\mathbb F_p$. Choose integers $b\ge0$, $u\ge1$ and odd $t\ge1$. At $x\in\mathbb F_p^\times$ define two residues

~~~math
 h_1=\frac12\sum_{i=0}^{t-1}x^{b+ui},\qquad
 h_t=\frac12\sum_{i=0}^{t-1}x^{t(b+ui)} .
~~~

**If both residues occur in $S_n(x)$, then $|S_n(x)|\ge\sqrt p/(\ln p)^{O(1)}$ on a set of primes of relative density one.** For every fixed $D>0$ this holds simultaneously for all nonzero multipliers and all $b,u,t\le n^D$, including choices made after observing $p,x$. In particular it applies at orders greater than $\sqrt p$. When the first $o(n)$ positions already contain a collision of distinct binary words, the same two hits give $|S_n(x)|=p^{1-o(1)}$.

More generally let $J,K$ be fixed positive integers. The set $K S_{Jn}(x)$ permits digits $0,\ldots,K$ at the first $Jn$ positions. Put $C=J\log_2(K+1)$. On a density-one set depending only on $D,J,K$, the two memberships $h_1,h_t\in K S_{Jn}(x)$ imply

~~~math
 \ln |S_n(x)|\ \ge\ \frac{\ln p}{\max(2,C)}
                       -O_{D,J,K}\!\left(\frac{n}{\ln(2n)}\right).
                                                                    \tag{1}
~~~

For $C<2$ the error is $O_{D,J,K}(\ln(2n))$. With a binary collision in the first $w\le n$ sites there is the additional bound

~~~math
                 C\ln |S_n(x)|\ge\ln p-w\ln3-O_{D,J,K}(\ln(2n)).     \tag{2}
~~~

## The two readings at a prime above two

Take any algebraic unit $\alpha$ and reduce it at any prime ideal above two in its field. Its residue $z$ is nonzero. If $\sum_{i<t}z^{b+ui}=0$, then $z^u\ne1$ since $t$ is odd. The geometric-sum identity gives $z^{ut}=1$. Consequently the second sum reduces to $t z^{tb}=z^{tb}\ne0$. Here and below $i$ ranges from zero to $t-1$.

Thus for at least one $j\in\{1,t\}$ the algebraic integer $B_j(\alpha)=\sum_{i<t}\alpha^{j(b+ui)}$ stays nonzero at that prime ideal. For every algebraic integer $v$ in the same field, $2v-B_j(\alpha)\ne0$. The choice of $j$ depends on the source and the progression and works for all $v$. At a modular root $x$ of the minimal polynomial, the two observed memberships supply a word representing the required half for whichever $j$ was selected.

## Counting primes for a moving target

Work on $X=2^{n-1}<p<2X$. Let $P$ be an irreducible monic unit factor of a nonzero signed word difference of width at most $n$. At a complex root $\alpha$, write $Y=|S_n(\alpha)|$ and $d=\deg P$. Then $d\le n$ and $H=\ln M(P)\le\frac12\ln n$ by Jensen and Parseval. Splitting a word into $J$ blocks and comparing digit alphabets bounds its number of distinct native values by $|K S_{Jn}(\alpha)|\le Y^C$. [Sharp comparison of digit alphabets](../../research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md#counting-the-larger-words)

For each progression choose $j$ by the argument above. Take one polynomial word per native value $v$. A modular hit at a root of $P$ makes $p$ divide the nonzero integer $N_{\mathbb Q(\alpha)/\mathbb Q}(2v-B_j(\alpha))$. Indeed words agreeing at $\alpha$ differ by a multiple of $P$ and agree also at $x$. The log absolute norm is at most

~~~math
 d\ln(2KJn+t)+H\max\{Jn,\ t(b+(t-1)u)\}\le n^{O_{D,J,K}(1)}
~~~

for sufficiently large $n$. There are only $(1+\lfloor n^D\rfloor)^3$ progression choices. Thus one source with $Y<\lceil2V\rceil$ allows at most $n^{O_{D,J,K}(1)}(2V+1)^C$ candidate primes. The count uses one native word per value of the selected target.

For clarity, the other estimates in the single-target argument are as follows. For $2\le V\le\sqrt{2X}$ there is a catalogue of $O(n^2V)$ signed-word factors marking every multiplier with $|S_n(x)|\le V$ across the dyad. For each factor with $Y\ge\lceil2V\rceil$, the difference norms of that many native endpoints give $O(V\ln(2n))$ primes where the reduced set has size at most $V$. For the remaining factors the native inequality $\ln Y/n\ge(1-M(P)^{-2})/2$ gives $M(P)<3$ for large $n$. The bounded-measure catalogue has size $\exp(O(n/\ln(2n)))$. [Catalogue, large-set merger estimate and bounded-measure count](ordinary-binary-growth-from-one-nonintegral-rational-digit-sum.md#a-small-catalogue-without-a-specified-collision-width)

Combining these bounds gives

~~~math
 O(n^2V^2\ln(2n))+
       \exp(O_{D,J,K}(n/\ln(2n)))V^C
~~~

exceptional primes. Set $V=X^{1/\max(2,C)}\exp(-A n/\ln(2n))$ with $A$ sufficiently large. When $C<2$ one can take $V=\sqrt X/n^3$. Both choices cost $o(X/\ln X)$ primes per dyad and prove (1). For (2) the $w$-site collision uses at most $w3^w$ factors. The two source-size estimates above bound the exceptional count for each $w$ by $w3^w n^{O_{D,J,K}(1)}V^C$. Take $V=(X/(3^wn^L))^{1/C}$ with $L$ large enough to sum over all $w$ at cost $o(X/\ln X)$. If $V<2$, (2) follows directly on enlarging its logarithmic error. Removing the exceptional primes in each dyad gives the asserted density. [Short-collision catalogue](ordinary-binary-growth-from-one-nonintegral-rational-digit-sum.md#a-short-collision-costs-only-its-coefficient-list)

## A primitive-root example

At $p=10007$, take $x=30$, $n=14$, $b=1$, $u=3$, $t=13$. The order is $10006$ since $5003$ is prime, $30^{5003}=-1$ and $30^2=900\bmod p$. The two target residues are $9057$ and $3021$. They are represented by the following ordinary subsets of the first fourteen exponents:

* For $9057$ use $1,2,3,4,5,6,8,9,10,11,12,13$.
* For $3021$ use $0,4,5,7,9,10,12$.

The recurrence $S_{j+1}=S_j\cup(S_j+30^j)$, started from $S_0=\{0\}$, gives $|S_{14}|=7924$ and $5004=1/2\notin S_{14}$. This example distinguishes the two-hit condition from literal half coverage. The unrestricted exponential growth bound at high-order multipliers remains open.
