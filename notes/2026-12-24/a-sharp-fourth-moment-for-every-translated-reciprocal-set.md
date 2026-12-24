# A sharp fourth moment for every translated reciprocal set

## Pair sums at any center

At an $n$-bit prime $p$ let $x$ have order at least $n$. Write

~~~math
 A=\sum_{r=0}^{n-1}\{0,x^r\},\qquad N=|A|,\qquad S=\ln N,\qquad
 C_c=\{1/(u-c):u\in A,\ u\ne c\}.
~~~

Use the [translated lift hypotheses](ordinary-integer-relations-at-every-translated-center.md#a-free-center-before-taking-reciprocals). Thus $x$ lifts to a nontorsion algebraic unit $\alpha$ of degree $d\to\infty$ and log Mahler measure $H$ with

~~~math
                 T=nH+d\ln n\sim S=o(\ln p),\qquad d\ln n=o(S).
~~~

These hypotheses hold at [retained near-minimizers of vanishing rate](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate).

**Theorem.** Uniformly for every $`c\in\mathbb F_p`$,

~~~math
 \boxed{\displaystyle
   \#\{(a,b,f,h)\in C_c^4:a+b=f+h\ne0,
             \ \{a,b\}\ne\{f,h\}\}\le N^{1+o(1)}.}                    \tag{1}
~~~

The pairs are compared as multisets. Repetition on either side is allowed. At retained near-minimizers the exponent one is attained for $c=0$ by the [four-entry construction](constructing-reciprocal-relations-in-the-binary-set.md#the-exponents-for-three-and-four-entries).

For any subset $`D\subset C_c`$ of size $M$, let $`R=|D\cap(-D)|`$. Its fourth moment, with expectation over uniform additive frequencies of the prime group, satisfies

~~~math
 \mathbb E_s\left|\sum_{a\in D}\exp(2\pi\mathrm i sa/p)\right|^4
             =2M^2-M+R^2-2R+O(N^{1+o(1)}).
~~~

Indeed the first two terms count identical multisets. The $R^2$ ordered collisions at zero include exactly $2R$ already counted. For a non-affine fractional linear map $u\mapsto b+t/(u-c)$, $t\ne0$, omit the pole. The same conclusions hold with exceptional sum $2b$ and opposites taken about $b$.

The proof adapts the [two counts for the Cayley cubic](constructing-reciprocal-relations-in-the-binary-set.md#two-counts-with-complementary-costs). The common center can increase the product of the embedding bounds by a large factor. The ratios used in both counts must then agree to high precision at the places responsible for the increase.

## A sharper finite condition

Fix one input minimizing $N$ at each dyadic length $n=2^j$. Uniform exponential growth, meaning $S\gg n$ for all sufficiently large inputs, is equivalent to the following condition.

For some fixed integer $h\ge2$ and some $\delta>0$, at every sufficiently late such length there exist $c$ and $`D\subset C_c`$ with $D\cap(-D)=\varnothing$ for which

~~~math
 \boxed{\displaystyle
 \#\left\{(\mathbf a,\mathbf b)\in D^h\times D^h:
      \sum_i a_i=\sum_i b_i,
      \ \mathbf a,\mathbf b\text{ have different multisets}\right\}
                 \ge N^{h-1+\delta}.}                               \tag{2}
~~~

Equivalently one may use **ordinary integer addition** and take

~~~math
       D=\{a\in\mathbb Z:p/3\lt a\lt p/2,\ c+t/a\in A\bmod p\}
~~~

for some $c,t$ with $t\ne0$. No prior size condition on $D$ is needed.

Under growth, take $c=0$. For the modular version keep all unpaired entries and one member of each opposite pair. In the integer version maximize $`|D|`$ over $t$, giving at least $N/7$ entries eventually by averaging. In both cases Cauchy–Schwarz gives at least $`|D|^{2h}/(hp)`$ ordered equalities. Remove at most $`h!|D|^h`$ identical multisets. Choose $h$ large enough that $(N/7)^h/p\to\infty$. This proves (2) with, for example, $\delta=1/2$.

If growth fails, take the arbitrarily late retained minimizing inputs with vanishing rate. Reduce the integer condition modulo $p$ and divide by $t$ when needed. Cancel the common multiset from each collision, leaving $l$ entries on either side. Necessarily $2\le l\le h$. The positions and common entries cost $`O_h(N^{h-l})`$ choices. The remaining $2l$ terms have no canceling pair. For $l\ge3$ the [translated unpaired count](ordinary-integer-relations-at-every-translated-center.md#lifting-one-common-center) gives at most $N^{2l/3+o(1)}\le N^{l-1+o(1)}$ choices. For $l=2$ use (1). Thus the count in (2) is at most $N^{h-1+o(1)}$, uniformly in the choices. This is where the full saving at four terms matters. Using only the earlier translated bound $N^{4/3-\eta}$ at $l=2$ for distinct entries would leave a term $N^{h-2/3-\eta}$ even before treating repetitions. The $h-2$ common entries can extend any nontrivial four-term collision, and the construction at $c=0$ shows that the exponent $h-1$ is attained in the modular version. Indeed independently orienting each opposite pair leaves a positive fraction of the constructed quadruples in expectation, since their entries are distinct up to sign. Append the same $h-2$ ordered entries on each side from the resulting set of size at least $(N-1)/2$.

Here are two sufficient conditions using only pairs. At the retained inputs every $`C_c`$ contains a Sidon subset of size $N^{1-o(1)}$, meaning all its unordered pair sums, including doubles, are distinct. Keep all unpaired entries and one member per opposite pair, then sample each remaining entry independently with probability $N^{-\epsilon}$ for any fixed $0\lt\epsilon\lt 1$. A nontrivial collision involves at least three entries, so (1) bounds the expected number sampled by $N^{1-3\epsilon+o(1)}$. Delete one element per surviving collision and then let $\epsilon$ tend to zero. Also any arithmetic progression of length $L$ contains at most

~~~math
              O\left(\sqrt L+L^{1/4}N^{1/4+o(1)}\right)               \tag{3}
~~~

members of $`C_c`$. For the intersection, $M^4/(2L)$ bounds its fourth moment from below since there are at most $2L$ pair sums. Use the upper bound above. In particular a progression inside $`C_c`$ has at most $N^{1/3+o(1)}$ distinct terms.

Consequently it suffices, at each sufficiently late minimizing input, to find even one center with no Sidon subset of size $N^{1-\delta}$, or one containing a progression of $N^{1/3+\delta}$ distinct terms, for a fixed $\delta>0$. The lower bound (2) and these possible obstructions remain open. The finite conditions still quantify over arbitrarily large lengths.

## Bounding the common divisor

Write $K=\mathbb Q(\alpha)$ and

~~~math
       W_\sigma=n\max(1,|\sigma\alpha|)^n,\qquad
                   \sum_\sigma\ln W_\sigma=T,
~~~

over all embeddings of $K$, counting both members of complex pairs. Let $`u_i\in K`$ be the integral binary readings of the four entries before translation and inversion, so $`|\sigma u_i|\le W_\sigma`$. Use signs $`\epsilon_1=\epsilon_2=1`$, $`\epsilon_3=\epsilon_4=-1`$.

A collision counted in (1) has no canceling pair. The [common-center lift](ordinary-integer-relations-at-every-translated-center.md#lifting-one-common-center) gives a single $z$ reducing to $c$ for all these collisions, provided any exist. The cleared polynomial has degree at most two, and each relation lifts to

~~~math
          \sum_i\frac{\epsilon_i}{u_i-z}=0
~~~

with no pole or canceling pair. When $[K(z):K]=2$, the [conic and divisor argument](ordinary-integer-relations-at-every-translated-center.md#the-fourth-order) gives $N^{o(1)}$ choices. The same argument allows repeated entries. Indeed two different pairs with equal sum and no common member give at least three points on the conic and its reflection, unless both pairs are doubles, which would make them identical. Three points still force the reflection about the center of the conic. This leaves $z\in K$.

Write $`[w]=\ln|\mathrm N_{K/\mathbb Q}w|`$ for a nonzero field element. Use the denominator ideal $\mathfrak B$ of $z$ and put

~~~math
 Q_f=\ln\mathrm N\mathfrak B,\quad
 q_\sigma=\ln\max(1,|\sigma z|/W_\sigma),\quad
 Q_a=\sum_\sigma q_\sigma,\quad Q=Q_f+Q_a .
~~~

In particular $Q=0$ for $z=0$. A useful nonzero algebraic integer is

~~~math
                          L=\sum_i\epsilon_i u_i .
~~~

If $L=0$, the two pairs of translated entries have equal sums. The common sum is nonzero by the exclusion of cancellation. Equal reciprocal sums therefore give equal products, forcing identical pairs.

At a prime ideal $\mathfrak p$ dividing $\mathfrak B$, put $`m_{\mathfrak p}=v_{\mathfrak p}(\mathfrak B)`$. Each $`u_i-z`$ has valuation $`-m_{\mathfrak p}`$. The relation and $`\sum_i\epsilon_i=0`$ give

~~~math
                   L=-\sum_i\frac{\epsilon_i u_i^2}{z-u_i}
~~~

by expanding $`u_i^2=(z-(z-u_i))^2`$. Thus $`v_{\mathfrak p}(L)\ge m_{\mathfrak p}`$. At embeddings with $`|\sigma z|\ge2W_\sigma`$ the same identity gives $`|\sigma L|\le 8W_\sigma^2/|\sigma z|`$. Elsewhere use $`|\sigma L|\le4W_\sigma`$. Hence

~~~math
                        [L]\le T-Q_a+O(d).
~~~

At all primes away from $\mathfrak B$ the minimum valuation of the $`u_i-z`$ also divides $L$ in the sense that $`v_{\mathfrak p}(L)\ge\min_i v_{\mathfrak p}(u_i-z)`$. Let $`G_0`$ be the integral ideal with these minimum valuations away from $\mathfrak B$ and zero valuation on $\mathfrak B$. We obtain

~~~math
                    \ln\mathrm N G_0\le T-Q+O(d).                    \tag{4}
~~~

Choose nonzero $b\in\mathfrak B$ with

~~~math
         |\sigma b|\le 2(|\Delta_K|^{1/2}\mathrm N\mathfrak B)^{1/d}
~~~

at every embedding by Minkowski. Here $`\ln|\Delta_K|\le d\ln d+2(d-1)H=o(S)`$ by the power basis bound. Thus $(b)=\mathfrak B J$ with $J$ integral of log norm $o(S)$. Put

~~~math
                 x_i=b\epsilon_i(u_i-z),\qquad G=J G_0.
~~~

The $`x_i`$ are nonzero algebraic integers with common divisor ideal $`G=\sum_i(x_i)`$ and $`[x_i]\le T+Q+o(S)`$. They satisfy $`\sum_i1/x_i=0`$ and $`x_i+x_j\ne0`$ for $i\ne j$. At primes of $\mathfrak B$ the valuations of the $`x_i`$ are all equal. Their ratios satisfy

~~~math
 \begin{aligned}
 v_{\mathfrak p}\left(\frac{x_i}{x_j}
                 -\frac{\epsilon_i}{\epsilon_j}\right)
          &\ge m_{\mathfrak p}\qquad(\mathfrak p\mid\mathfrak B),
 \\ \sigma(x_i/x_j)&=\frac{\epsilon_i}{\epsilon_j}
                   +O(e^{-q_\sigma})\qquad(q_\sigma\ge\ln 2).
 \end{aligned}                                                       \tag{5}
~~~

Both statements follow by subtracting the two unscaled readings. We use $`v_{\mathfrak p}(0)=+\infty`$.

## Factoring the entries

Apply the [factorization of the four coordinates](constructing-reciprocal-relations-in-the-binary-set.md#factoring-the-four-coordinates). A fractional ideal is small when its coprime numerator and denominator have log norms $o(S)$. For any permutation $i,j,k,l$ of the four indices, the factorization gives

~~~math
 \begin{aligned}
         (x_i)&=G Y_j Y_k Y_l Z_{ij} Z_{ik} Z_{il},
           \\ x_i&=g y_j y_k y_l z_{ij}z_{ik}z_{il},
   \\ z_{ij}v_{ij}&=z_{ik}z_{il}y_j+z_{jk}z_{jl}y_i,
 \\ v_{ij}&=-v_{kl},\qquad
 v_{ij}v_{ik}=z_{il}^2 y_j y_k-z_{jk}^2 y_i y_l .
 \end{aligned} \tag{6}
~~~

Each lower-case factor in the second line generates the corresponding integral ideal up to a small fractional ideal. The $`Y_i`$ are pairwise coprime and the $`Z_{ij}=Z_{ji}`$ are pairwise coprime for distinct unordered pairs. Also $`Y_i`$ is coprime to $`Z_{ij}`$. All $Y,Z$ are coprime to $\mathfrak B$ because the entire valuation at such primes was assigned to $G$. The $`v_{ij}`$ are nonzero with small denominator ideals. All embedding logs of all factors are $O(S)$ in absolute value, as in that factorization, since $Q\le T+O(d)$ by (4).

Use the [ideal and generator counts](constructing-reciprocal-relations-in-the-binary-set.md#counting-four-entries-in-varying-fields). We record the integer parts of all embedding logs at total log cost $O(d\ln S)=o(S)$. Within these bins an element $w$ with small denominator ideal costs at most $[w]+o(S)$ in log count, and splitting a specified nonzero product into boundedly many such elements costs $o(S)$. The same error covers replacing log sums from bins by actual values. Fix $g$ at cost $[g]+o(S)$ and write

~~~math
             U=T+Q-[g],\qquad U\ge2Q-o(S),                          \tag{7}
~~~

where the last inequality uses $`[g]=\ln\mathrm N G_0+o(S)`$ and (4). Thus it remains to count the other factors at log cost at most $U-Q+o(S)$.

## Counting a ratio with a prescribed modulus

In each application we count nonzero pairs $(r,s)$ of products of the $`y,z_{ij}`$ variables. Their respective underlying integral ideals in (6) are coprime to each other and to $\mathfrak B$. We have fixed the embedding bins, so $[r]+[s]$ is known up to $O(d)$. Suppose for any two candidates the determinant $\Delta=rs'-r's$ satisfies

~~~math
  \sum_{\mathfrak p\nmid\mathfrak B}
        v_{\mathfrak p}(\Delta)\ln\mathrm N\mathfrak p\ge D-o(S)
                        \qquad(\Delta\ne0).                           \tag{8}
~~~

One can always take $D=0$ because the denominator ideals are small. In two applications a linear relation gives an additional divisor and thus a larger $D$.

Suppose for some fixed $\lambda\in K^\times$ and $`m\in\{1,2\}`$ the expression $\lambda(r/s)^m$ equals one of

~~~math
             x_i/x_j,\qquad
             (x_i/x_j)(x_l/x_k),\qquad
             1+x_j/x_i\quad(\epsilon_i=\epsilon_j).
~~~

Fix the expression and indices throughout the count. The sign restriction is needed only in the last case. We claim that the log count of pairs is at most

~~~math
                    \boxed{([r]+[s]-D-Q)_++o(S)} .                  \tag{9}
~~~

First, any fixed ratio costs only $o(S)$ in log count. Indeed the fractional ideal $(r)+(s)$ is small by coprimality up to small factors, so record it at this cost. Proportional pairs then differ by a unit bounded at every embedding by the fixed bin widths. There are at most $\exp(O(d))$ such units by packing and the norm lower bound for a nonzero algebraic integer.

At the finite places, take one candidate with ratio $`R_0`$ and compare all ratios $R=r/s$ to it. By (5), at each prime of $\mathfrak B$ with $`m_{\mathfrak p}>v_{\mathfrak p}(2)`$ we have

~~~math
      v_{\mathfrak p}((R/R_0)^m-1)\ge
                         m_{\mathfrak p}-v_{\mathfrak p}(2).
~~~

Indeed the target on the right of the specified ratio constraint is congruent to a fixed unit or to 2 with precision $`m_{\mathfrak p}`$. For $m=2$ split into at most two classes at that prime by requiring $`R/R_0`$ to agree with one of $1,-1$ to precision at least $`m_{\mathfrak p}-2v_{\mathfrak p}(2)`$. This follows by factoring the difference of squares since the smaller valuation of the two factors is at most $`v_{\mathfrak p}(2)`$. Take no partition when the required precision is nonpositive. There are $\exp(o(S))$ combined classes by the divisor bound for $\mathfrak B$. Within one class the valuation of the difference of two ratios, divided by $`R_0`$, is at least the indicated positive precision. The valuations of $r,s,r',s'$ and the reference pair at primes of $\mathfrak B$ have sum of absolute values weighted by log norm $o(S)$ because their underlying ideals are coprime to $\mathfrak B$. Since $`\sum_{\mathfrak p}v_{\mathfrak p}(2)\ln\mathrm N\mathfrak p=d\ln2`$, (8) gives

~~~math
                          [\Delta]\ge D+Q_f-o(S)                     \tag{10}
~~~

for distinct ratios in a class. At the ignored primes of $\mathfrak B$ we used the small denominators and lost at most $`2v_{\mathfrak p}(2)`$ units of precision per prime.

For the archimedean count let $`b_{\sigma r},b_{\sigma s}`$ be the upper endpoints of log bins for $r,s$ of bounded width, obtained by adding the constituent bins. Use the coordinates

~~~math
               \rho_\sigma(R)=
                  e^{b_{\sigma s}-b_{\sigma r}}\sigma(R).
~~~

Their absolute values lie between two positive absolute constants. When $`q_\sigma`$ exceeds an absolute constant, (5) gives $`(\sigma(R/R_0))^m=1+O(e^{-q_\sigma})`$. Thus $`\rho_\sigma(R)`$ lies in at most two discs or intervals of radius $`O(e^{-q_\sigma})`$, by factoring the difference of squares when necessary. For bounded $`q_\sigma`$ the same radius bound holds after enlarging the constant. For $0\lt\theta\le1$, use a grid of diameter $`\theta e^{-q_\sigma}`$ in each such region. Over all embeddings, using conjugate cells in a complex pair, the number of product cells is at most $\exp(O(d))\theta^{-d}$.

Two ratios in the same cell satisfy

~~~math
             [\Delta]\le [r]+[s]-Q_a+d\ln\theta+O(d)
                        \qquad(\Delta\ne0),
~~~

by $\Delta=ss'(R-R')$. Choose $`-d\ln\theta=([r]+[s]-D-Q)_++o(S)`$ with a positive error exceeding all preceding errors, using bin endpoints to set the scale. Then (10) excludes distinct ratios in a cell of a fixed finite class. The cell count proves (9).

## The first count

For any labeling $i,j,k,l$ put

~~~math
             A_{ij}=[y_i]+[y_j]+[z_{ik}]+[z_{il}]
                                     +[z_{jk}]+[z_{jl}].
~~~

First count the two products in

~~~math
                    \frac{y_j z_{ik}z_{il}}{y_i z_{jk}z_{jl}}
                              =\frac{x_i}{x_j}.
~~~

Their underlying ideals are coprime by (6). Apply (9) with $D=0$ and split the products into their factors at total cost $`(A_{ij}-Q)_++o(S)`$. This fixes the nonzero product $`z_{ij}v_{ij}`$ by (6), so record both factors at cost $o(S)$.

Next use

~~~math
        \frac{y_i z_{jk}}{z_{ij}z_{il}}\frac{z_{kl}}{y_k}
                          =\frac{x_k}{x_i},\qquad
        -v_{ij}z_{kl}=z_{ik}z_{jk}y_l+z_{il}z_{jl}y_k.
~~~

Count $`(z_{kl},y_k)`$ by (9). Their underlying ideals are coprime. The second equation implies (8) with $`D=[z_{ik}]+[z_{jk}]`$. Indeed multiplying the determinant by $`z_{il}z_{jl}`$ gives $`-z_{ik}z_{jk}`$ times the corresponding determinant with $`y_k`$ replaced by $`y_l`$. The two coefficients have coprime underlying ideals, and all the other denominators are small. More explicitly at primes in $`Z_{ik}Z_{jk}`$ this forces valuation at least that ideal's exponent up to the valuations of small ideal errors, and elsewhere the small denominators suffice. The ideal $`Z_{ik}Z_{jk}`$ is coprime to $\mathfrak B$. This justifies adding its full log norm up to $o(S)$.

The pair determines $`y_l`$. By (6),

~~~math
          A_{ij}+[z_{kl}]+[y_k]-[z_{ik}]-[z_{jk}]
                              =[x_l]-[g]\le U+o(S).
~~~

Thus after fixing $g$ this count costs at most

~~~math
               (A_{ij}-Q)_++(U-A_{ij}-Q)_++o(S).                    \tag{11}
~~~

Whenever $`A_{ij}\le U+o(S)`$ this is at most $U-Q+o(S)$ by (7) and $`A_{ij}\ge-o(S)`$.

## The second count

Choose $i,j$ of like sign and $k,l$ of the other sign. Write

~~~math
        P=\sum_a[y_a],\qquad Z=[z_{il}]+[z_{jk}],\qquad B=P+Z.
~~~

This time begin with all four $y$ variables and $`z_{il},z_{jk}`$. Use

~~~math
          \frac{y_j y_k}{y_i y_l}\left(\frac{z_{il}}{z_{jk}}\right)^2
                             =\frac{x_i x_l}{x_j x_k}.
~~~

If $P\ge Z$ fix $`z_{il},z_{jk}`$ at cost $Z+o(S)$ and use (9) on the two $y$ products, then split them. If $P\lt Z$ fix the four $y$ variables at cost $P+o(S)$ and use (9) on the squared ratio. Both pairs have coprime underlying ideals. In either case the log count is at most

~~~math
                       B-\min(Q,\max(P,Z))+o(S).
~~~

The last identity in (6) now prescribes the nonzero product $`v_{ij}v_{ik}`$, so fix both factors at cost $o(S)$.

The remaining count uses

~~~math
 \begin{aligned}
       \frac{v_{ij}}{z_{il}y_j}\frac{z_{ij}}{z_{ik}}
                                  &=1+\frac{x_j}{x_i},
              \\ v_{ij}z_{ij}&=z_{il}y_j z_{ik}+z_{jk}y_i z_{jl}.
 \end{aligned}
~~~

The first identity is why we chose like signs. For the pair $`(z_{ij},z_{ik})`$ the second identity gives (8) with $`D=[z_{jk}]+[y_i]`$. Indeed multiplying the determinant by $`z_{il}y_j`$ makes it a multiple of $`z_{jk}y_i`$ up to small denominators, as in the first count. The ideals $`Z_{il}Y_j`$ and $`Z_{jk}Y_i`$ are coprime since $`Y_i`$ is coprime to $`Z_{il}`$ and $`Y_j`$ to $`Z_{jk}`$. After this choice we recover $`z_{jl}`$ and then $`z_{kl}`$ from (6). Since

~~~math
            B+[z_{ij}]+[z_{ik}]-[z_{jk}]-[y_i]
                            =[x_i]-[g]\le U+o(S),
~~~

the total after fixing $g$ is at most

~~~math
            B-\min(Q,\max(P,Z))+(U-B-Q)_++o(S).                     \tag{12}
~~~

Whenever $B\le U+o(S)$ this is at most $U-Q+o(S)$. Indeed for $B\le U-Q$ this follows immediately up to small ideal errors. Otherwise the saving needed is $B+Q-U$, at most $Q+o(S)$ and also at most $B/2+o(S)$ by (7). Now $\max(P,Z)\ge B/2$.

## Choosing between the two counts

Let $`F=\sum_{a\lt b}[z_{ab}]`$. Keep the like-sign choice of $i,j$. Compare (11) applied to the pairs $il$ and $jk$ with (12). We have

~~~math
          \frac{A_{il}+A_{jk}}2=P/2+F-Z,\qquad
          \frac{(A_{il}+A_{jk})/2+B}{2}
            =3P/4+F/2=\frac14\sum_a[x_a]-[g]\le U+o(S).
~~~

Hence one of $`A_{il},A_{jk},B`$ is at most $U+o(S)$. All comparisons can be made from the recorded bins up to $O(d)$. The corresponding count costs at most $U-Q+o(S)$. Restoring $[g]+o(S)$ gives $T+o(S)$ in log count. The map from the ordered readings to the four signed $`x_i`$ is injective for fixed $b,z$ and signs, so this proves (1).

## Three against one

The same upper bound $N^{1+o(1)}$ holds for relations $a+b+f=h$ in $`C_c`$ with no canceling pair after moving $h$ to the left. For $[K(z):K]\ge2$ use the [cubic derivative argument](ordinary-integer-relations-at-every-translated-center.md#the-fourth-order). The product of the three differences from the entry on the one-term side remains nonzero even if entries on the three-term side repeat. For $z\in K$ the cleared cubic has leading coefficient two, so $2z$ is integral. At every embedding $`|\sigma z|\le3 W_\sigma`$. Otherwise multiplying the reciprocal equation by $-z$ gives four terms each within $1/2$ of its sign, whereas the signs sum to two. Thus $`2\epsilon_i(u_i-z)`$ are integral entries bounded by $`8W_\sigma`$. The [integral Cayley count](constructing-reciprocal-relations-in-the-binary-set.md#counting-four-entries-in-varying-fields) applies with total log radius $T+O(d)$.

For the integer interval in (2), every signed modular four-term equality with no canceling pair therefore costs at most $N^{1+o(1)}$ choices. Four like signs are impossible since a sum of four entries lies strictly between $4p/3$ and $2p$.
