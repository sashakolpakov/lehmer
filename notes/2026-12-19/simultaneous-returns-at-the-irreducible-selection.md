# Simultaneous returns at the irreducible selection

A large overlap of two binary words contains a translated sum of **two copies of the same set**, one multiplied by the original multiplier. The sum is direct and takes up the full logarithmic size of the overlap. The same two copies fit at every intermediate start. We can require disjoint positions for the two inputs and keep their starting words fixed while both inputs vary independently.

The set has a further property that can be tested without binary words. Adding a copy multiplied by any of the powers with exponent one through $n$ gives the square of its size. A third copy gives a linear increase in log size up to a specific cutoff. A fourth copy extends the linear growth to twice that cutoff. We determine both curves at the same set.

## A test using a single subset of a prime field

Use natural logarithms. Failure of uniform exponential growth of the ordinary binary supports forces the following configuration along a sequence of primes $p$ of bit length $n=2^j$ tending to infinity. There are $x\in\mathbb F_p^\times$, a set $E\subset\mathbb F_p$ containing zero, and a positive integer $m$. Put $u=\ln|E|$, $X=E+x\cdot E$ and $c_t=x^t+x^{-t}$. They satisfy

~~~math
  \frac{n}{\ln n\,(\ln\ln n)^2}\ll m\ll\frac{n}{\ln n},
  \qquad \frac{n(\ln\ln n)^3}{(\ln n)^4}\ll u=o(m),
  \qquad \mathop{\mathrm{ord}}_p(x)>2n .
~~~

For every $1\le t\le n$ we have

~~~math
  \boxed{\begin{aligned}
       |E+x^t\cdot E|&=|E|^2,
       \\ \ln|X+x^t\cdot E|&=u\big(2+\min(t/m,1)\big)+o(u),
       \\ \ln|X+x^t\cdot X|&=u\big(2+\min(t/m,2)\big)+o(u),
       \\ \ln|E+c_t\cdot E|&=u\big(1+\min(t/m,1)\big)+o(u),
       \\ \ln|E+E|&=u+o(u).
  \end{aligned}}                                                       \tag{1}
~~~

Dots denote scalar multiplication. Errors are uniform in $t$. For any fixed number of distinct indices $1\le t_1<\cdots<t_l\le m$, we have simultaneously

~~~math
       \ln |E+c_{t_1}\cdot E+\cdots+c_{t_l}\cdot E|
                =u(1+t_l/m)+o(u).                                    \tag{2}
~~~

In particular, ruling out (1) alone suffices for uniform growth. One may impose (2) and the extra conditions below as well. We do not prove the exclusion.

## An exact size comparison with the largest overlap

Use the [irreducible selection](selecting-an-irreducible-polynomial-at-the-original-prime-width.md#the-conclusion-at-one-prime) under failure of uniform growth. For every minimizing pair on those widths, put
$`B=\{\sum_{i=0}^{n-1}b_i x^i:b_i\in\{0,1\}\}`$,
$S=\ln|B|$, $Q=2S-\ln|B+x^n\cdot B|$ and

~~~math
      N=\max_z|B\cap(z+x^n\cdot B)|,\qquad
                 m=\left\lfloor\frac{nQ}{2(S-Q)}\right\rfloor .
~~~

Here is the additional requirement on $E$. Take any fixed $r\ge2$ and scalars $\lambda_1=1$, $\lambda_2=x$, $\lambda_3,\ldots,\lambda_r$ in the prime field. For the additional scalars require only

~~~math
                  \ln |B+\lambda_i\cdot B|=S+o(Q).                    \tag{3}
~~~

For example any fixed list of integral Laurent polynomials evaluated at $x$ works, by shifting a bounded number of endpoints and using the [digit count (3)](selecting-an-irreducible-polynomial-at-the-original-prime-width.md#extra-digits). For each start $0\le s\le n$ there are pairwise disjoint masks $I_{s,i}\subseteq [s,s+n)$ of integer sites and fixed binary readings $a_{s,i}$ on these masks, such that

~~~math
   a_{s,i}+\lambda_i\cdot E\ \subseteq\ B(I_{s,i})\qquad (1\le i\le r),
   \quad B(I)=\left\{\sum_{t\in I} b_t x^t:b_t\in\{0,1\}\right\}.       \tag{4}
~~~

In particular all independent choices $e_i\in E$ give a binary reading
$\sum_i a_{s,i}+\sum_i\lambda_i e_i$ in the same width-$`n`$ interval. The set $E$ can depend on the list. For every such list we can achieve (1), (2), (4) and

~~~math
                  \boxed{\qquad 2\ln|E|=\ln N+o(Q)=Q+o(Q).\qquad}     \tag{5}
~~~

For any prime, (4) at the two extreme starts and directness at $t=1$ imply $|E|^2\le N$. This follows by setting the other inputs to zero and translating the two copies of $E+x\cdot E$ back to the first and last words.

Consequently there is another sufficient test. Take just $r=2$. Prove for some fixed $\epsilon,\eta>0$, at all sufficiently large bit lengths $n=2^j$ with $S\le\eta n$ and order at least $n$, that $|E|^2\le N^{1-\epsilon}$ whenever (4) holds and all the sums $E+x^t\cdot E$ for $1\le t\le n$ are direct. It suffices even to restrict to $\ln N\ge n/(\ln n)^4$. This test compares two finite maxima at the same prime.

## A large set of simultaneous changes

Let $D=\bigcap_{s=0}^n x^s\cdot(B-B)$. For every fixed positive integer $a$ and $0\le k\le 3n$, write $Z_a=a(B-B)$ for an additive sum. We shall use

~~~math
       \ln |Z_a\cap x^k\cdot Z_a|\le (S-kH)_++o(Q),
       \qquad H=\ln M(\alpha)=\frac{S-Q+o(Q)}n .                      \tag{6}
~~~

Here $\alpha$ is the selected nontorsion unit. Its polynomial $P$ is the whole nontorsion part of the minimizing gcd, and the binary partition at $\alpha$ agrees with the one at $x$. The selected rates tend to zero with the next dyadic rate asymptotic to the current one, as in [the selection proof](selecting-an-irreducible-polynomial-at-the-original-prime-width.md#one-nontorsion-factor). Thus we can use the [two extreme blocks bound (4)](reducing-the-common-signed-sums-at-the-size-of-the-excess.md#bounding-one-fiber) in $O=\mathbb Z[\alpha]$ with loss parameter $S-nH=(1+o(1))Q$. At threshold zero, increasing the digit bound by a fixed factor changes the error by $O_a(\deg P)=o(Q)$. The polynomial lifting assertion transfers the count to $x$ since all degrees are $O(n)$ and all coefficient one-norms are polynomial in $n$. This proves (6), including the case of only one start. A fiber of $B+x^n\cdot B$ has size at most $N$ by digit complementation, and subtracting a single point from a largest overlap embeds it into $Z_1\cap x^n\cdot Z_1$. Hence
$e^Q\le N\le e^{Q+o(Q)}$.

We need an anchored version of the [disjoint representations at every start](reducing-the-common-signed-sums-at-the-size-of-the-excess.md#disjoint-representations-at-every-start). There is a set $W$ containing zero with
$\ln |W|=Q+o(Q)$ such that **each** of $r$ disjoint masks at **each** start contains a translate of $W$ among its binary readings. In particular $W-W\subseteq D$.

Indeed $\ln |D|=Q+o(Q)$ by the [law for common sums](reducing-the-common-signed-sums-at-the-size-of-the-excess.md#the-law) and exact lifting. For $h=n/4$, take the four intervals $[ih,ih+n-h)$, $1\le i\le4$. Every start contains one of them in its width-$`n`$ word. The proof of the cited law gives a subset of $D$ of log size $Q+o(Q)$ lying in the signed set of each of these intervals. Use the colorings there with a fixed power of two at least $r$. For each interval with full binary set $A$ and color set $A'$ we have $\ln |3A|-\ln|A'|=o(Q)$. Intersect the current set $W'$ successively with a suitable translate of each $A'$. The average over $W'-A'$ retains a fraction at least $|A'|/|3A|$, since $W'\subseteq A-A$ and $-A$ is a translate of $A$. There are only a fixed number of intersections. Subtracting one member at the end gives the asserted $W$. This retains the translating parameters that precede the final differencing in the cited argument.

## Taking half the logarithmic size by reflection

The [reciprocity argument for a unit of small measure](asymmetric-widths-for-a-signed-ratio.md#the-entire-original-prime-width) gives the involution $\tau$ of $K=\mathbb Q(\alpha)$ sending $\alpha$ to $\alpha^{-1}$. Define the rational linear involution

~~~math
                         R(v)=\alpha^{2n-1}\tau(v).
~~~

Identify the signed sets with their native lifts. All the identifications are unambiguous by exact lifting. The map $R$ reflects the sites $0,\ldots,2n-1$ and preserves $D$ since it interchanges starts $s$ and $n-s$. On either eigenspace $V$ of $R$ the map

~~~math
               V\times V\longrightarrow K,\qquad (v,w)\mapsto v+\alpha^t w
~~~

is injective for every $t\ne0$. Indeed applying the reflection to a zero sum gives $v+\alpha^{-t} w=0$, forcing $v=w=0$. All applications below through $t=n$ transfer to the prime by lifting. The same lifting at $T^a-1$, $1\le a\le 2n$, gives the order claim.

Take $F=(1-R)W\subseteq 2D$ in the negative eigenspace. Then $|F+x\cdot F|=|F|^2$, and $F+x\cdot F$ lies in $Z\cap x^n\cdot Z$ with $Z=Z_2+x\cdot Z_2$. The latter intersection has size at most $e^{Q+o(Q)}$. For clarity, for any symmetric $Z$ one has

~~~math
            |Z\cap x^n\cdot Z|\ |B+x^n\cdot B|\le |B+Z|^2 .             \tag{7}
~~~

For each $b+x^n b'$ choose one representation. Pair it with an element $v$ of the intersection and send the pair to $(b+v,b'-x^{-n}v)$. This is injective. Here $|B+Z|\le e^{S+o(Q)}$ by the digit count, since shifting a word by one adds just one endpoint. This gives $\ln|F|\le Q/2+o(Q)$. A largest fiber of $1-R$ in $W$, translated by one of its members to contain zero, now gives

~~~math
                E_0\subseteq W-W\subseteq D,\qquad
            R(v)=v\quad(v\in E_0),\qquad \ln |E_0|\ge Q/2-o(Q).        \tag{8}
~~~

The same upper bound as for $F$ applies to $E_0$.

## Placing each weighted copy on its own positions

For any $\lambda$ put $\Delta(\lambda)=\ln |B+\lambda\cdot B|-S$. We have

~~~math
          \ln |D-\lambda\cdot D|\le Q+2\Delta(\lambda)+o(Q).         \tag{9}
~~~

Apply (7) to $Z=Z_1+\lambda\cdot Z_1$. The left set in (9) lies in its intersection. By complementation $|B+Z|=|3B+\lambda\cdot(2B)|$. For nonzero $\lambda$ the Ruzsa triangle inequality twice gives

~~~math
 |3B+\lambda\cdot(2B)|
    \le \frac{|4B|}{|B|}|B+\lambda\cdot(2B)|
    \le \frac{|4B||3B|}{|B|^2}|B+\lambda\cdot B|.
~~~

The digit count bounds the prefactor by $e^{o(Q)}$. The zero scalar is immediate.

Starting with $E_0$, retain a subset whose $\lambda_i$ multiple lies in a translate of $W$, successively for every $i$. Indeed for a current subset $U$, averaging over $W-\lambda_i\cdot U$ gives a fraction at least $|W|/|D-\lambda_i\cdot D|$. Equations (3) and (9) show that the total log loss is $o(Q)$. For the first two scalars the same bound follows from the digit count and one extra endpoint. Translate the final set by one of its members to obtain $E$ containing zero. Its native lift is still fixed by $R$. Each $\lambda_i\cdot E$ lies in $W-w_i$ for some $w_i\in W$. On the $i$-th mask at each start, use as anchor the reading corresponding to $w_i$ in the translated copy of $W$. This proves (4) and (5), and gives

~~~math
         X=E+x\cdot E\subseteq D,\qquad |X|=|E|^2.                     \tag{10}
~~~

The inclusion follows by subtracting the joint anchor from the two-mask reading. All claims of directness in (1) follow from (8) and the injectivity on the fixed space. Also $2E+x\cdot(2E)=2X\subseteq 2D$ is direct in the two copies of $2E$. Thus (6) gives $\ln |2E|=u+o(Q)$.

## Three and four copies at power shifts

For $1\le t\le n$, both $X+x^t\cdot E$ and $X+x^t\cdot X$ lie in $x^t\cdot Z_2\cap x^n\cdot Z_2$ by (10). The first and last common starts are $t,n$. Thus (6) bounds both log sizes by $Q+tH+o(Q)$. Trivial cardinality bounds also give $3u$ and $4u$ respectively.

For four copies, consider a fiber of $(v,w)\mapsto v+x^t w$ on $X^2$. Subtracting one member gives distinct second-coordinate differences $z$ with $z,x^t z\in 2D$. Hence $x^t z\in Z_2\cap x^{n+t}\cdot Z_2$. By (6) the fiber has log size at most $(Q-tH)_++o(Q)$. Dividing $|X|^2$ by the largest fiber proves

~~~math
             \ln|X+x^t\cdot X|=Q+\min(tH,Q)+o(Q).
~~~

For three copies take the same map on $X\times E$. Now the set $L$ of second-coordinate differences from one member of a fiber is fixed pointwise by $R$. Since $x^t z\in 2D$ for $z\in L$, reflecting gives $x^{-t}z\in 2D$ as well. In this argument negative powers lift by clearing a common monomial. Thus $L\subseteq x^{-t}\cdot(2D)\cap x^t\cdot(2D)$. In particular $L+x\cdot L$ has digit bound four at both starts $1-t$ and $n+t$. It is direct by reflection. Translating the starts by $t-1$ and applying (6) gives

~~~math
        2\ln|L|\le (S-(n+2t-1)H)_++o(Q)=(Q-2tH)_++o(Q).
~~~

Dividing $`|X|\,|E|`$ by this bound on the fiber size gives the matching lower estimate, so

~~~math
             \ln|X+x^t\cdot E|=Q+\min(tH,Q/2)+o(Q).
~~~

The different cutoffs arise because the third copy alone forces both extreme representations of each difference.

## The growth curve for sums of a power and its inverse

For $1\le t\le n$ put $Y=E+c_t\cdot E$. In the native model each member of $Y$ is fixed by $R$, since $\tau$ fixes $\alpha^t+\alpha^{-t}$. Thus

~~~math
           |Y|^2=|Y+x\cdot Y|=|X+c_t\cdot X|.                        \tag{11}
~~~

For a fiber of $(v,w)\mapsto v+c_t w$ on $X^2$, subtract one point. The second-coordinate differences $z$ are distinct, and both $z,c_t z$ belong to $2D$. Representing $z$ at starts $t$ and $n-t$ gives

~~~math
     x^t z=c_t z-x^{-t}z\in Z_4,\qquad
     x^{-t}z=c_t z-x^t z\in x^n\cdot Z_4 .
~~~

Hence $x^t z\in Z_4\cap x^{n+2t}\cdot Z_4$. By (6) the log size of any fiber is at most $(Q-2tH)_++o(Q)$. Using (10) and (11),

~~~math
                    2\ln |Y|\ge 2Q-(Q-2tH)_+-o(Q).
~~~

For $2t\le n$, $X+c_t\cdot X$ has signed representations with digit bound three at starts $t$ and $n-t$. Equation (6) gives $2\ln|Y|\le Q+2tH+o(Q)$. Always $|Y|\le |E|^2$, and $Q=o(nH)$, so

~~~math
       \boxed{\displaystyle
                 \ln |E+c_t\cdot E|=Q/2+\min(tH,Q/2)+o(Q).}           \tag{12}
~~~

For a fixed list as in (2) the lower bound follows using its last term. The upper bound uses exactly the same two starts $t_l,n-t_l$ with digit bound $1+2l$ in (6), since all smaller shifts fit too. Directness in (11) continues to hold for the sum of all the terms.

Finally $u\sim Q/2$, $mH\sim Q/2$, $H\sim S/n\to0$. The bounds on $m,u$ follow from [the two-sided size estimates (1)](selecting-an-irreducible-polynomial-at-the-original-prime-width.md#the-conclusion-at-one-prime). Substituting in the three formulas gives (1) uniformly, since the expressions saturate beyond their respective cutoffs. The remaining question is whether such a set $E$ can exist at these scales.
