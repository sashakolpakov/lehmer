# Cycles and predecessor mass in the doubling graph of ordinary subset sums

At an odd prime $p$, take $n=\lceil\log_2 p\rceil$, $x\in\mathbb F_p^\times$, and let $A$ be the ordinary subset sums of $1,x,\ldots,x^{n-1}$. Make a directed graph on the distinct values of $A$. Its labeled edges are
~~~math
                        z\longrightarrow 2z+e,\qquad e\in\{0,1\},
~~~
whenever the endpoint belongs to $A$. The doubling is by the integer two at every multiplier $x$. For $k\ge1$ let $D_k$ be the probability that the sum of a **fair binary word** is the terminal vertex of a walk of length $k$ in the graph. Repeated vertices and loops are allowed in this probability.

There is an absolute $C$ and a set of primes of relative density one on which, simultaneously for all $x$, the following hold for sufficiently large $p$.

* If the graph contains a directed cycle of length at least two, a vertex with two incoming edges, or an undirected cycle after deleting the loops, then $|A|\ge\sqrt p\exp(-Cn/\ln(2n))$. For undirected cycles retain the two edges when opposite directions connect the same pair. The assertion has no length cutoff. The adjacency matrix after removing the vertices $0,-1$ is nilpotent whenever the stated size bound fails.
* Fix $0<\eta\le1$ and put $D=\lfloor1+\log_2(1/\eta)\rfloor$. If $\operatorname{ord}_p x\ge n$ and $D_1\ge\eta$, then $|A|\ge 2^{n/(4D)}$ for all sufficiently large such primes. A fixed positive mass suffices even when the graph is a forest.
* On the benchmark filter consisting of a short binary collision and a small observed support, the explanation in terms of a forest and the bound on predecessor mass below apply at **every** sufficiently large prime. [Finite-field definition of the filter](a-shorter-fourier-window-for-the-first-drop-after-a-binary-collision.md)

## Lifting all the edges at once

Work first on $X=2^{n-1}<p\le 2X$ and put $V=\sqrt X\exp(-K n/\ln(2n))$ for a sufficiently large absolute $K$. The short-collision catalogue across this dyad supplies $O(n^2 V)$ irreducible monic unit factors of signed words. Every $x$ with $|A|\le V$ reduces at least one such factor $P$ to zero. If the ordinary support $A_P$ at a complex root $\alpha$ of $P$ has at least $\lceil2V\rceil$ distinct elements, counting mergers of that many representatives excludes $O(V\ln(2n))$ primes per factor. For each remaining factor the finite native estimate $n^{-1}\ln|A_P|\ge(1-M(P)^{-2})/2$ bounds $M(P)$ by three. There are only $\exp(O(n/\ln(2n)))$ bounded-measure factors of degree at most $n$, including cyclotomics. [Catalogue, merger count and bound on the number of factors](ordinary-binary-growth-from-one-nonintegral-rational-digit-sum.md#a-small-catalogue-without-a-specified-collision-width)

For each such small native support, take one word for each $u\in A_P$. Discard primes in the dyad dividing any nonzero norm of
~~~math
               u-v\quad\hbox{or}\quad 2u+e-v
               \qquad(u,v\in A_P,\ e=0,1).
~~~
There are $O((2V+1)^2)$ norms per factor. Each has log absolute value at most $d\ln(3n+1)+(n-1)\ln M(P)=O(n\ln(2n))$, by bounding the evaluation at each conjugate, where $d=\deg P$. Thus each norm costs $O(\ln(2n))$ primes. Together with the large-support merger count this costs $o(X/\ln X)$ primes for sufficiently large $K$. At every surviving input with $|A|\le V$, reduction identifies $A_P$ bijectively with $A$, preserves every binary word fiber, and preserves all edges in both directions. This identifies every walk regardless of its length. Changing the absolute constant absorbs the comparison between $X$ and $p$.

On the benchmark filter take the factor obtained from its short collision. It has $d\le\sqrt{\ln n}$ and $\ln M(P)<0.16237$ at every sufficiently large prime by the short-window argument. Here the displayed bound for the log norm is strictly smaller than $\ln p$. No prime has to be discarded. More generally the same direct lift holds at any source satisfying $d\ln(3n+1)+(n-1)\ln M(P)<\ln p$. [Degree and measure on the filter](a-shorter-fourier-window-for-the-first-drop-after-a-binary-collision.md#a-source-determined-by-a-short-ordinary-collision)

## Forest structure and a cycle with no double predecessor on its vertices

In the order $R=\mathbb Z[\alpha]$, the two possible last digits are distinct modulo $2R$. Each vertex therefore has at most one incoming edge. A directed cycle of length $t$ based at $z$ gives $(2^t-1)z=-b$ with $0\le b\le 2^t-1$. As $z$ is an algebraic integer, it must be $0$ or $-1$. These extremes use all-zero or all-one digits, respectively, so only fixed loops occur. Deleting the loops leaves a directed acyclic graph with indegree at most one. Its underlying multigraph is a forest: every undirected cycle would supply at least one incoming edge to each of its vertices on average, hence exactly one each, forming a directed cycle. Removing $0,-1$ gives a graph with no directed cycles, so the corresponding adjacency matrix is nilpotent. The lifting result proves the first size assertion.

For an algebraic family of examples, take $t\ge2$ and $p>2^{t+1}$ with $x=2$. Here $A=\mathbb F_p$ by ordinary base-two representation. The $t$ residues
~~~math
                   -2^j/(2^t-1),\qquad 0\le j<t ,
~~~
form an induced directed cycle with exactly one incoming edge **within this vertex set**. Doubling follows the cycle until the last vertex, where adding one after doubling returns to the first. To check for additional edges, clear the denominator. For a vertex other than the last the unwanted digit one would give $2^{j+1}-(2^t-1)=2^i\bmod p$, impossible by its sign and the stated size of $p$. At the last vertex plain doubling gives the distinct power $2^t$. Thus long cycles can certify growth by the incidences on their own vertices alone. The full support in this example also contains other edges.

## How much word mass can have predecessors

Suppose the graph lifts as above, and put $L=\lfloor n/d\rfloor$. Then for every $k\ge1$,
~~~math
 D_k\le
 \left(\frac1{2^k}\sum_{s=0}^{2^k-1}
       |\cos(\pi s/2^k)|^L\right)^{d-1}.                               \tag{1}
~~~
In particular $D_1\le 2^{1-d}$. The right side of (1) also bounds the chance that the ordinary endpoint belongs to any prescribed coset of the integer line in $R/2^kR$.

Indeed the end of such a path lies in the integer line $\mathbb Z\cdot1$ modulo $qR$, where $q=2^k$. The additive group $R/qR$ is free of rank $d$ over $\mathbb Z/q\mathbb Z$. Its subgroup generated by $1$ has size $q$ and its annihilator has size $q^{d-1}$. Orthogonality bounds the probability of lying on the line or any of its cosets by the average, over the annihilator, of the absolute characteristic function of the fair word. Split the positions into $L$ consecutive blocks of size $d$ and discard any remaining factors, whose moduli are at most one. Each block of powers is a basis of $R$, since multiplication by $\alpha$ is an integral automorphism. In the dual coordinates $s_i\bmod q$ of a block the Fourier product is $\prod_i|\cos(\pi s_i/q)|$. The line annihilator is a single linear equation in these coordinates with at least one odd coefficient, since $1$ is primitive. Deleting the factor from that coordinate leaves $d-1$ freely uniform coordinates. Hölder's inequality with exponent $L$ for the $L$ blocks proves (1), independently of their relative orientations.

If $D_1\ge\eta$ a lifted source has $d\le D$. A cyclotomic source of bounded $d$ has bounded conductor ($r\le2\varphi(r)^2$), so its reductions cannot have order at least $n$ for large $p$. By the house bound, some conjugate of a nontorsion unit has modulus at least $2^{1/(4d)}$. Equivalently one can use a conjugate of the inverse and reverse each word. Taking positions $0,4d,8d,\ldots<n$ makes all binary sums distinct by geometric domination of the largest changed power. Their number is at least $2^{n/(4D)}$. This transfers to $A$ by the word-fiber bijection. Outside the small-support case the previously obtained square-root threshold is already larger. This proves the second assertion. [Dimitrov's house bound](https://annals.math.princeton.edu/articles/22975)

Estimate (1) also shows that, for growing $d$ and $n/d\to\infty$, making the observed walk deeper suppresses the accessible word mass. For example, for $2^k\le\sqrt L$, its parenthesis is at most $2^{-k}(1+2\sum_{j\ge1}e^{-\pi^2 L j^2/(2\cdot4^k)})$, using $\cos t\le e^{-t^2/2}$ on $[0,\pi/2]$ and symmetry. A uniform lower bound on predecessor mass at all high-order multipliers is not established. The graph criteria quantify which measurable configurations already imply positive exponential growth.

## A long path suffices even at tiny predecessor mass

Delete the vertices $0$ and $-1$. Any directed path of length $t$ in a lifted graph satisfies
~~~math
       t\ln2\le 2\ln n+2(n-1)H/d+\ln2,\qquad H=\ln M(P).              \tag{2}
~~~
For a path starting at $u$ and ending at $v$, iteration gives $v=2^tu+b$ for $0\le b<2^t$. With an integer start the deleted vertices imply $|v|\ge2^t$. On the other hand $|v|^d\le n^d e^{(n-1)H}$ by bounding every conjugate of its word. If $u$ is nonrational, let $s=[\mathbb Q(u):\mathbb Q]\ge2$, also the degree of $v$. The discriminant of the minimal polynomial of $v$ is $2^{ts(s-1)}$ times that of $u$, by the formula in conjugate differences. The Vandermonde row norm estimate for that discriminant gives the bound $s^s M(v)^{2(s-1)}$ from above. Here $M(v)$ is the usual measure of the monic minimal polynomial of the algebraic integer $v$. Taking all field embeddings with multiplicity gives $M(v)^{d/s}\le n^d e^{(n-1)H}$. Take logarithms and use $(\ln s)/(s-1)\le\ln2$. This proves (2).

For example, take a sequence on the indicated density-one primes with $g=n^{-1}\ln |A|\to0$ and with a path of length $t$ satisfying $t/\ln n\to\infty$. Then $H\le-\tfrac12\ln(1-2g)=(1+o(1))g$ by the native count. A cyclotomic source would already contradict (2). For a nontorsion source Dimitrov gives $d\ge(\ln2)/(4H)$. Thus
~~~math
       g\ge (1-o(1))\frac{\ln2}{\sqrt8}\sqrt{t/n}.
~~~
In particular any directed path of length at least a fixed positive fraction of $n$, after the two specified vertices have been removed, forces a fixed positive growth exponent even if only one word traverses that path. For sublinear paths there is a stronger asymptotic penalty. Equation (2) gives $d=O(nH/t)$. Along the slow sequence $H\to0$, $d\to\infty$ by bounded-degree finiteness and $n/t\to\infty$. Voutier's effective Dobrowolski bound gives $H>\tfrac14(\ln\ln d/\ln d)^3$. The function $(\ln\ln u)/(\ln u)$ decreases for $u>e^e$, so
~~~math
                    g\gg\left(\frac{\ln\ln(n/t)}{\ln(n/t)}\right)^3 .
~~~
For example $t\ge n/(\ln n)^B$ with fixed $B>0$ gives $g\gg_B(\ln\ln\ln n/\ln\ln n)^3$. [Voutier's effective height bound](https://arxiv.org/pdf/1211.3110#page=3)

## A bound above the square root at every prime for short nine-site collisions

Suppose two different ordinary words already agree within the first $b=o(n/\ln n)$ sites, differing at at most a fixed $K$ positions. If the doubling graph has a vertex with two incoming edges or has a cycle other than a fixed loop (including an undirected cycle after the loops are dropped), then at **every prime** along the sequence one has
~~~math
 \liminf\frac{\ln |A|}{\ln p}\ge \frac{I(B)}{B},
 \qquad B=\tfrac12\ln K,\qquad
 I(h)=\ln2-h_2\!\left(\frac{1-\sqrt{1-e^{-2h}}}{2}\right),              \tag{3}
~~~
where $h_2(z)=-z\ln z-(1-z)\ln(1-z)$. For $B<\ln2$ the indicated type of graph obstruction is impossible for all sufficiently large $p$. For $K\le9$ whenever such a sequence exists, (3) is greater than $0.51$.

In fact take any monic irreducible factor $P$ of the trimmed signed difference marking $x$. It has $d<b$ and $H\le B$ by Parseval and Jensen. The existence of the graph obstruction contradicts a simultaneous lift, so $d\ln(3n+1)+(n-1)H\ge\ln p$ and hence $H\ge\ln2-o(1)$. Take
~~~math
         l=\min\!\left(n,\left\lfloor
                    \frac{\ln p-d\ln(3n+1)-1}{H}\right\rfloor\right).
~~~
All ordinary binary equality relations through $l$ lift by the simpler difference-norm bound, since $d\ln l+(l-1)H<\ln p$. Also $lH/\ln p\to1$, whether $l=n$ or $l<n$. The finite native largest-atom inequality gives $\ln|S_l(\alpha)|\ge l I(H)$. The function $I$ is concave with $I(0)=0$, so $I(H)/H\ge I(B)/B$. This proves (3). For $B=\ln3$ the argument of $h_2$ is less than $0.029$, and $h_2(z)\le z(1-\ln z)$. Thus $I(\ln3)>\ln2-0.029(1-\ln 0.029)>0.51\ln3$. [Native largest-atom theorem](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)
