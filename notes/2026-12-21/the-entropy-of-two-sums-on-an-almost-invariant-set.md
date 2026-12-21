# The entropy of two sums on an almost invariant set

## The distribution of the number of representations

Use the [almost invariant sets](additive-doubling-and-one-almost-invariant-set.md#the-finite-question).
For each fixed integer $m\ge2$ let $p$ tend to infinity through primes.
Take $n=\lfloor\sqrt p\rfloor$, $x$ of order greater than $\sqrt p$
and $`W\subset\mathbb F_p`$ with

~~~math
                  |W|=n,\qquad |W\cap xW|\ge (1-1/m)n .
~~~

Take $X,Y$ independent and uniform on $W$. Define

~~~math
 r_W(z)=|\{(a,b)\in W^2:a+b=z\}|,\qquad
 C=\ln\frac{n}{r_W(X+Y)},\qquad F(v)=1-(1-v)_+^2\quad (v\ge0).
~~~

The random variable $C$ is nonnegative. In natural units of Shannon
entropy $\mathcal H$ we have

~~~math
         \mathbb E C=\mathcal H(X+Y)-\ln n
                    \le\ln\frac{|W+W|}{|W|}.
~~~

Write $h$ for the infimum of positive log Mahler measures of algebraic
units. Define $`P_m(u)`$ as the upper limit over primes of the maximum
of $\Pr(C\le u)$ over the stated inputs, and $`e_m`$ as the lower limit
of the minimum of $\mathbb E C$. An empty maximum contributes zero and
an empty minimum contributes infinity.

**Theorem.** For every $v>0$,

~~~math
 \boxed{\displaystyle
       \lim_{m\to\infty} P_m(mv)=F(v/h),\qquad
       \lim_{m\to\infty}\frac{e_m}{m}=\frac h3 .}                    \tag{1}
~~~

Here $F(v/h)=1$ if $h=0$. The function $F$ is the distribution
function of the distance between two independent uniform points in
$[0,1]$. Thus a uniform exponential loss in the number of
representations for **any fixed positive fraction of pairs** would
suffice for positive growth, even along an unbounded sequence of $m$.
There is no doubling hypothesis.

The final section shows that the largest normalized additive energy
is $m^{-2+o(1)}$, independently of whether $h$ is positive.

For a quantitative statement let $`h_m`$ be the least log Mahler
measure of any nonzero nontorsion algebraic number of degree at most
$100m$. The minimum exists by the coefficient bound at bounded degree
and measure. Nonunits have log measure at least $\ln2$, whereas the
real root of $T^3-T-1$ has log measure less than $\ln(4/3)$.
Hence $`h_m\downarrow h`$. For all sufficiently large $m$ and all $u\ge0$,

~~~math
 \boxed{\displaystyle
       P_m(u)\le F\left(\frac{u+50\ln m}{m h_m}\right)+m^{-4},
       \qquad e_m\ge\frac{m h_m}{3}-50\ln m-1 .}                    \tag{2}
~~~

In particular the [degree estimate (3)](the-second-term-in-the-fourth-root-bound.md)
gives

~~~math
           e_m\ge\left(\frac34-o(1)\right)m
                         \left(\frac{\ln\ln m}{\ln m}\right)^3 .     \tag{3}
~~~

Indeed if $`h_m\to0`$, the minimizing degrees tend to infinity
and $(\ln\ln d)/\ln d$ is eventually decreasing. A positive limiting
$`h_m`$ gives (3) directly.

## A bound on the largest fiber at long lags

Suppose along a sequence that $`B\subset\mathbb F_p`$,
$`|B|\to\infty`$, $`|B|=o(p)`$, $`\mathop{\mathrm{ord}}_p(y)\to\infty`$,
$`|B+B|\le K|B|`$ and $`|B+yB|=O(|B|)`$ for fixed $K\ge2$.

On a subsequence there is a fixed nonzero nontorsion algebraic
number $\alpha$ of degree at most $`\lfloor\log_2 K\rfloor`$, with
log Mahler measure $H$, such that for every fixed integer $a\ge1$,
eventually

~~~math
       \max_z|\{(b,b')\in B^2:b-y^a b'=z\}|
                  \le 2K |B|e^{-aH}.                                \tag{4}
~~~

Indeed $`|B-yB|\le |B+B|\,|B+yB|/|B|=O(|B|)`$ by Ruzsa's
triangle inequality through $-B$. Some difference occurs at least
$`|B|^2/|B-yB|\gg |B|`$ times. This gives positive affine overlap
at one step. Pass to a subsequence with convergent doubling ratio
and use [the pointwise overlap estimate (4)](additive-doubling-and-one-almost-invariant-set.md#a-pointwise-overlap-estimate-at-every-fixed-lag)
at $B,y$. Its exponent $`f_\alpha(a)`$ is at least $aH$.
The factor two allows the starting prime to depend on $a$.

## Popular diagonals along two runs

Fix $0\le u\le m$ and any target $`S\subseteq\mathbb F_p`$ of size
at most $n e^u$. We will first apply the result to the popular sums

~~~math
             S=\{z:r_W(z)\ge n e^{-u}\},\qquad |S|\le n e^u .
~~~

Remove zero for the decomposition into runs, keeping the original
definition of $S$. The remaining points of $W$ are disjoint runs
$a,xa,\ldots,x^{L-1}a$ along the nonzero orbits. There is no whole
orbit because the order exceeds $n$. There are at most $n/m$ starts
by the overlap hypothesis. Cut each run into pieces of length at
most $m^2$, using full pieces followed by one remainder if necessary.
Call these pieces runs from now on. There are at most $n/m+n/m^2$
of them.

For an ordered pair of starts $(a,b)$ with lengths $L,M$, let
$D(a,b)$ be the set of differences $j-i$ for which

~~~math
             x^i a+x^j b\in S,\qquad 0\le i\lt L,\quad 0\le j\lt M .
~~~

Put $`a_m(u)=\min(m,\lceil u+10\ln m\rceil)`$. We show that for each
fixed sufficiently large $m$ and fixed $u$, for all large enough
primes, uniformly in $S$, all but at most $m^{-8}n^2$ ordered pairs
of starts satisfy

~~~math
              |D(a,b)|\le1+\frac{2(u+45\ln m)}{h_{a_m(u)}}.          \tag{6}
~~~

Suppose the assertion fails along a sequence. For every violating
pair choose positions $`(i_0,j_0),(i_1,j_1)`$ giving the least and
greatest differences $`d_0,d_1`$, respectively. There are at most
$m^{12}$ choices for the two lengths and four positions, so after
passing to a subsequence some fixed choice gives a graph $E$ of
at least $\rho n^2$ violating pairs, with $\rho=m^{-20}$.
We regard $a$ as the row and $b$ as the column. On every edge,

~~~math
             a+x^{d_l} b\in x^{-i_l} S\qquad(l=0,1).               \tag{7}
~~~

### Finding columns of bounded doubling

Discard columns of degree less than $\rho n/2$. At least $\rho n^2/2$
edges remain. Call an ordered pair of columns bad if they have fewer
than $\lambda n$ common rows, with $\lambda=\rho^3/2048$.
The sum over row neighborhoods of their numbers of bad pairs is at
most $\lambda n^3$. There are at least $\rho n/4$ rows of degree at
least $\rho n/4$. One such row has neighborhood $R$ containing at
most $`4\lambda n^2/\rho\le |R|^2/32`$ bad pairs. Keep the columns in
$R$ with at most $`|R|/4`$ bad partners in $R$, obtaining a set $B$
of size at least $\rho n/8$.

For a good pair $b,c$, the difference $b-c$ occurs in the differences
of $`x^{-j_0}S`$ with at least $\lambda n$ representations, using the
common rows in (7). Thus the set of good differences has size at most
$n e^{2u}/\lambda$. Any two members $b,b'\in B$ have at least $`|R|/2`$
intermediates $c\in R$ with both pairs good. The representations
$b-b'=(b-c)+(c-b')$ are distinct for these $c$. Consequently

~~~math
      |B-B|\le \frac{8n e^{4u}}{\rho\lambda^2},\qquad
      \frac{|B+B|}{|B|}\le
        \left(\frac{|B-B|}{|B|}\right)^2
                      \ll \rho^{-18}e^{8u}.                          \tag{8}
~~~

The second inequality is the [minimal growth bound (6)](the-index-of-a-powered-order-in-ordinary-binary-sums.md#repeated-generating-lists-in-a-finite-abelian-group)
with base $-B$ and summand $B$. In particular the doubling ratio is
at most $`K=2^{100a_m(u)}`$ for all sufficiently large $m$. Indeed its
logarithm is at most $8u+360\ln m+O(1)$ and $u\le m$.

### A common stride without a loss per diagonal

Keep all the edges on columns of $B$, obtaining a graph $E'$ with
at least $\delta n^2$ edges, where $\delta=\rho^2/16$.
Pass to a subsequence on which for every possible position $(i,j)$
the density relative to $n^2$ of edges of $E'$ with
$x^i a+x^j b\in S$ has a limit. Let $D$ consist of all differences
$j-i$ arising at positions with positive limiting density. Then $D$
has endpoints $`d_0,d_1`$ and violates the bound in (6). Indeed all
other positions together account for $o(n^2)$ edges, and every
remaining edge violates (6).

For each $d\in D$ we claim $`|B-x^{d-d_0}B|=O(n)`$, with the constant
allowed to depend on the chosen subsequence. Use the edges of
positive density witnessing $d$ at a fixed position $(i,j)$.
There are $\gg n^3$ triples $(a,b,b')$ where both $(a,b)$ and
$(a,b')$ are among these edges, by summing the squares of the
row sizes. Thus $\gg n^2$ ordered pairs $(b,b')$ have $\gg n$
common such rows. For each of these pairs

~~~math
         x^{d_0}b-x^d b'
              =(a+x^{d_0}b)-(a+x^d b')
~~~

has $\gg n$ representations in $`x^{-i_0}S-x^{-i}S`$. The corresponding
values of $b-zb'$ for $`z=x^{d-d_0}`$ therefore form a set $T$ of
size $O(n)$. For arbitrary $c,c'\in B$, use all these pairs to write

~~~math
              c-zc'=(c-b)+(b-zb')+z(b'-c').
~~~

The triples on the right are distinct and belong to
$(B-B)\times T\times z(B-B)$. By (8) there are $O(n^3)$ triples
available for all values of the left side, proving the claim.

Put $`g=\gcd\{d-d_0:d\in D\}>0`$ and $y=x^g$. Ruzsa's triangle
inequality gives

~~~math
   \frac{|B-x^{a+b}B|}{|B|}
       \le\frac{|B-x^a B|}{|B|}\frac{|B-x^b B|}{|B|}.
~~~

The ratio is unchanged by negating the exponent. By Bézout,
$`|B-yB|=O(n)`$ and then $`|B+yB|\le |B-yB|\,|B+B|/|B|=O(n)`$
by the same inequality. The order of $y$ tends to infinity.
Apply (4) on a further subsequence with this $K$,
so $`H\ge h_{a_m(u)}`$. Notice that

~~~math
              q=(d_1-d_0)/g\ \ge\ |D|-1 .                           \tag{9}
~~~

We used the other diagonals only to produce the common stride.
The graph $E'$ still has density at least $\delta$.

### Counting paths by their endpoints

Take an integer $t\ge1$. Consider walks on $E'$ of length $2t$,

~~~math
                  B_0,A_1,B_1,\ldots,A_t,B_t ,
~~~

where $`B_i`$ are columns and $`A_i`$ are rows. Write $T$ for the
zero-one matrix of $E'$, padding with zeros to size $n$ by $n$.
With $\mathbf1$ the all-ones vector the number of walks is

~~~math
 \begin{aligned}
 \langle\mathbf1,(T^\top T)^t\mathbf1\rangle
    &\ge n\left(\frac{\|T\mathbf1\|_2^2}{n}\right)^t
      \ge n(\delta n)^{2t}.
 \end{aligned} \tag{10}
~~~

The first inequality is Jensen's inequality on the nonnegative
eigenvalues of $T^\top T$ with weights from the unit vector
$\mathbf1/\sqrt n$. The second uses
$\langle\mathbf1,T\mathbf1\rangle\ge\delta n^2$.

For each walk record the $2t$ values

~~~math
          U_i=A_i+x^{d_0}B_{i-1},\qquad
          V_i=A_i+x^{d_1}B_i\qquad(1\le i\le t).
~~~

Each has at most $n e^u$ possibilities by (7). The record determines
one combination of the endpoints by telescoping,

~~~math
          x^{d_0}(B_0-y^{tq}B_t)=\sum_{i=1}^t y^{(i-1)q}(U_i-V_i).
~~~

Given $`B_0`$, the record determines the entire walk successively.
By (4) at the fixed exponent $tq$, at most $2K n e^{-tqH}$ endpoint
pairs give any one value of the combination. Consequently

~~~math
                 n(\delta n)^{2t}\le (n e^u)^{2t}\,2K n e^{-tqH}.
~~~

For every fixed $t$ this holds at all sufficiently large primes
on the same subsequence. Cancel $n^{2t+1}$, take logs, divide by
$t$ and then let $t\to\infty$. We get

~~~math
          (|D|-1)h_{a_m(u)}\le qH\le 2(u+\ln(1/\delta))
                                \le2(u+45\ln m),
~~~

by (9) and the choice of $\delta$. This contradicts the violation
of (6) and proves it.

The proof used only the size bound on the target. It also works for
$x^i a-x^j b\in S$ by replacing all column labels $b$ by $-b$,
keeping the same run lengths and positions.

## From diagonals to the distribution

Use $`S=\{z:r_W(z)\ge ne^{-u}\}`$ and $`h_{a_m(u)}\ge h_m`$.
The exceptional start pairs in (6) account for at most $m^{-4}n^2$
ordered point pairs, since each start pair contributes at most $m^4$.
Pairs involving zero cost at most another $2n$ in this count.
For the other pairs define centered positions in their respective runs by

~~~math
                  I=i-(L-1)/2,\qquad J=j-(M-1)/2 .
~~~

Among all sets of at most $a$ diagonals $j-i$ in an $L$ by $M$
rectangle, with $a$ a positive integer, the most points are covered
by taking diagonals nearest to the center. Indeed the count at
$z=J-I$ on its integer or half-integer grid is
$`\max(0,\min(L,M,(L+M)/2-|z|))`$. The nearest $a$ diagonals
lie within $`|z|\le a/2`$, allowing a tie at the boundary, or this
interval covers the whole rectangle. Thus the total number of
popular pairs on the nonexceptional rectangles is at most the
number of point pairs over **all** the rectangles satisfying

~~~math
                |I-J|\le \tfrac12+(u+45\ln m)/h_m .
~~~

Take two independent uniform points of $`W\setminus\{0\}`$ and add
independent uniform random variables on $[-1/2,1/2]$ to their
centered positions. The two resulting variables are independent
with the same density, bounded by

~~~math
               D_0=\frac{n}{n-1}\left(\frac1m+\frac1{m^2}\right).
~~~

Indeed each run contributes at most $1/(n-1)$ to the density, since
its unit intervals have disjoint interiors. For two independent
variables of this law the probability of distance at most $b$ is
at most $`F(D_0 b)`$. Applying the common continuous distribution
function gives two independent uniforms on $[0,1]$, and the function
is $`D_0`$-Lipschitz.

The smoothing changed the distance by at most one. Hence

~~~math
       \Pr(C\le u)\le m^{-4}+\frac2n+
           F\left(D_0\left(\tfrac32+\frac{u+45\ln m}{h_m}\right)\right).
~~~

Take the upper limit at fixed $m,u$. Since $u\le m$ and $`h_m\le1`$,
this proves the first bound in (2) for all sufficiently large $m$.
For $u>m$ the bound is automatic. Integrate the complementary
probabilities on $`[0,m h_m]`$, applying Fatou's lemma along any
sequence of inputs. The integral of $1-F(v)$ on $[0,1]$ is $1/3$,
the shift of the threshold costs at most $50\ln m$ and the exceptional
probability costs at most $`m^{-4}m h_m`$. This proves (2).

## Attaining the limiting distribution and entropy

Fix a nontorsion unit $\alpha$ of degree $d$ and log measure
$H\lt1/2$. Use the [disjoint translated levels and their box bound (7)](additive-doubling-and-one-almost-invariant-set.md#a-construction-of-the-required-size)
at fixed $m$. Along the primes supplied there, $W$ has $m$ disjoint
levels of size $L=\lfloor n/m\rfloor$, indexed by $0,\ldots,m-1$,
and a final partial level of size less than $m$. It meets the required
overlap and order conditions. For each pair of full levels $i,j$
the possible sums lie in a set of size at most

~~~math
                 (1+o(1))L\exp\big(|i-j|H+d\ln2\big).                \tag{11}
~~~

By conditioning on both level indices, then adding their entropy of
at most $2\ln(m+1)$, we obtain

~~~math
        e_m\le 2\ln(m+1)-\ln m+d\ln2
                         +H\,\frac{m^2-1}{3m}.
~~~

Here the mean of $`|i-j|`$ for two independent uniform full levels
is $(m^2-1)/(3m)$ by summing $2r(m-r)/m^2$ over $`1\le r<m`$.
The partial level has probability $`O_m(1/n)`$ and its conditional
entropy contribution is $`O_m((\ln p)/n)=o(1)`$. Let $m\to\infty$
after dividing by $m$, then take $H$ down to $h$. Together with
(2) this proves the entropy limit in (1).

For the distribution, each sum with $C>mv$ has fewer than
$n e^{-mv}$ representations in all of $W^2$. By (11) the conditional
probability of this event on full levels $i,j$ is at most

~~~math
                 (1+o(1))m\exp\big(|i-j|H+d\ln2-mv\big).
~~~

For any fixed $`0<\epsilon<v`$, keep full level pairs with
$`|i-j|H\le m(v-\epsilon)`$. On them the displayed upper bound tends
to zero after taking $p\to\infty$ and then $m\to\infty$. The fraction
of retained pairs tends to $F((v-\epsilon)/H)$ by the same diagonal
count. Let $\epsilon\downarrow0$ and then $H$ decrease to $h$.
This proves the lower bound in the first limit of (1). The reverse
bound follows from (2) and $`h_m\to h`$.

Thus for example it would suffice to find $c>0$ such that for
arbitrarily large $m$ and all sufficiently large $p$ every eligible
$W$ has at least half its ordered pairs giving sums with at most
$n e^{-cm}$ representations. Equation (2) gives a threshold of
order $m(\ln\ln m/\ln m)^3$ in the exponent for this median test.
The linear threshold remains open.

## Additive energy has polynomial decay

Put

~~~math
       \mathcal E(W)=\frac{1}{n^3}\sum_z r_W(z)^2
               =\Pr(X+Y-Z\in W)=\mathbb E e^{-C},
~~~

where $Z$ is another independent uniform point of $W$. Let $`E_m`$
be the upper limit over primes of the largest $\mathcal E(W)$
under the original hypotheses. Then

~~~math
 \boxed{\displaystyle
      \frac1{m^2}\ll E_m\ll
             \frac1{m^2}\left(\frac{\ln m}
                  {h_{\lceil12\ln m\rceil}}\right)^2
                =m^{-2+o(1)}.}                                     \tag{12}
~~~

For the upper bound, consider triples of nonzero points in runs with
starts $a,b,c$ and positions $i,j,k$. Put $u=2\ln m$ in (6) and
write $`D_*`$ for its right side. Fixing the third start $c$, use
the target

~~~math
                  S_c=\bigcup_{0\le k\lt m^2}(W+x^k c).
~~~

It has size at most $m^2 n$. Whenever
$x^i a+x^j b-x^k c\in W$ we have $`x^i a+x^j b\in S_c`$.
Except for $m^{-8}n^2$ pairs of starts $a,b$ at this $c$, at most
$`D_*`$ values of $j-i$ are possible. Summed over $c$, the exceptions
account for at most $m^{-4}n^3$ point triples, since the first two
runs have product of lengths at most $m^4$ and the third lengths
sum to at most $n$.

Likewise fix $b$ and use the signed version of (6) at the target
$`\bigcup_{0\le j\lt m^2}(W-x^j b)`$ for $x^i a-x^k c$.
Outside another $m^{-4}n^3$ exceptional triples, at most $`D_*`$
values of $k-i$ are possible for each triple of starts. Therefore
each remaining triple of starts contributes at most $`L_a D_*^2`$
point triples, where $`L_a`$ is the length of the first run. Summing
$`L_a`$ over $a$ and counting the starts $b,c$ gives

~~~math
         \mathcal E(W)\le \frac3n+2m^{-4}
                           +\left(\frac1m+\frac1{m^2}\right)^2 D_*^2.
~~~

The first term covers triples involving zero. This proves the upper
bound in (12), with the last asymptotic by the degree estimate used in (3).

For the lower bound take the disjoint levels used for (11) with the
fixed cubic unit above. At each of the $m$ full levels the $L^2$
ordered pairs have at most $(1+o(1))2^d L$ sums by (11). They
contribute at least $(1-o(1))2^{-d}L^3$ to the unnormalized energy
by Cauchy's inequality. We can add these contributions since they
count disjoint quadruples. Dividing by $n^3$ and taking the upper
limit gives $`E_m\ge 2^{-d}/m^2`$.
