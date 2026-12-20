# Linear growth on all subintervals of a binary word

A [jump of one independent dilate](the-last-independent-dilate-at-a-small-unit.md#a-jump-of-one-slot-with-prescribed-cardinalities) forces the logarithm of the number of sums to be nearly linear on **every** subinterval. The proof uses three strides, intersections of shifted sets of sums, and cyclic rotations of representatives. It also recovers the individual logarithms from one binomial average and treats sparse prescribed cardinalities.

At an odd prime $p$ let $n=\lceil\log_2 p\rceil$ and let $x$ have order at least $n$. For $v\in\mathbb F_p^\times$ write

~~~math
  A_l(v)=\left\{\sum_{i=0}^{l-1}b_i v^i:b_i\in\{0,1\}\right\},
  \qquad A_{l,k}(v)=\left\{\sum_{i=0}^{l-1}b_i v^i:
                    b_i\in\{0,1\},\ \sum_i b_i=k\right\}.
~~~

Use $`A_0(v)=\{0\}`$, $s=|A_n(x)|$, and $mA$ for a sum of $m$ copies of $A$ when $m$ is a nonnegative integer. A field element such as $v$ acts by scalar multiplication in $vA$. Cardinalities on intervals of length $l$ starting elsewhere are unchanged by multiplication by a power of $v$.

## Finite bounds from the jump

Assume $\mathcal P_D$ in the linked note, with

~~~math
       D\ge816,\quad U=\lfloor D/204\rfloor,\quad
       n\ge1000D,\quad \lfloor n^{1/(10(D+2))}\rfloor\ge D.
~~~

Only one scalar passing the simultaneous tests on the indices $0,\ldots,D$ is needed. For every positive integer $q$ with $4q\le U$ put

~~~math
        v=x^q,\qquad z=q\ln s,\qquad
        E=\frac{q\ln p}{D^2},\qquad f(l)=\ln |A_l(v)|.
~~~

Then

~~~math
  \boxed{\begin{aligned}
     |f(l)-lz/n|&\le21E                          &&(0\le l\le n),
   \\ \ln\frac{|mA_l(v)|}{|A_l(v)|}
          &\le(8m+12)E              &&(0\le l\le2n,\ m\ge1).
  \end{aligned}}                                                        \tag{1}
~~~

For $1\le l\le n$ and $|k/l-1/2|\le1/(2000D)$ we also have

~~~math
      \boxed{\displaystyle
       \frac{lz}n-42E-\ln n\le\ln|A_{l,k}(v)|\le\frac{lz}n+21E.}       \tag{2}
~~~

The [sparse version](#counts-away-from-the-middle) uses the error at a higher stride. The [binomial average](#recovering-every-length-from-one-integer) removes the unknown slope $z/n$.

### What the weight assignments imply

The $D$ unit slots give $s^D\le p$. For any $1\le a\le U$ and $|j-n/2|\le n/(1000D)$, put $b=\lfloor(D+1)/a\rfloor$ and $r=D+1-ab$. Take $b$ slots of weight $a$ with cardinality $j$, and $r$ slots of weight one at a nearest integer to $n/2$. There are at most $D+1$ slots. Counting the distinct tuples over all targets gives

~~~math
                |A_{n,j}(x^a)|^b s^r\ge p^{1+1/(5D)} .
~~~

On the other hand $A_n(x^a)\subseteq A_{an}(x)$ and splitting into $a$ blocks gives $|A_{an}(x)|\le s^a$. Hence

~~~math
   0\le a\ln s-\ln|A_{n,j}(x^a)|
    \le\frac{(D+1)\ln s-(1+1/(5D))\ln p}{b}
    \le\frac{4\ln p}{5Db}\le\frac{a\ln p}{D^2}.                        \tag{3}
~~~

Indeed $ab>D+1-a\ge4D/5$. In particular $z-E\le f(n)\le z$.

### Three strides suffice for the support

Write $A_l=A_l(v)$ for this proof. Set $B=A_n(v^2)$ and $C=A_{2n}=B+vB$. For the support bounds (1) the only hypotheses needed are

~~~math
           f(n)\le z,\qquad \ln|B|\ge2z-2E,\qquad
           f(4n)\ge4z-4E .                                             \tag{4}
~~~

They follow from (3) at $q,2q,4q$, using $A_n(v^4)\subseteq A_{4n}$. Conversely all arguments for (1) apply for arbitrary $v\ne0$ and $z,E\ge0$ satisfying (4). In particular $f(n)\ge z-E$ by splitting into four blocks. Each $A_l$, and also $B$, is a translate of its negative by complementation.

Put $K=|C|/|B|\le e^{2E}$. We first show that

~~~math
                   |mC|\le K^{2m}|C|\qquad(m\ge1).                     \tag{5}
~~~

Here is a short sumset argument. For nonempty finite sets $F,G$ choose a nonempty $X\subseteq F$ minimizing $\kappa=|X+G|/|X|$. For every finite $Z$,

~~~math
                          |Z+X+G|\le\kappa |Z+X| .
~~~

Indeed add the translates indexed by $Z$ one at a time. If $X'\subseteq X$ is the part already covered in the new translate of $X$, the corresponding translate of $X'+G$ is already covered in the sum with $G$. The increase there is at most $|X+G|-|X'+G|\le\kappa(|X|-|X'|)$. Iteration gives $|X+mG|\le\kappa^m|X|$.

Apply this first with $F=vB,G=B$ to choose $X\subseteq vB$ with $|X+mB|\le K^m|X|$. Interchanging the two sets also gives $|(m+1)(vB)|\le K^{m+1}|B|$. For each element of $mC$ fix one decomposition $a+b$ with $a\in mB,b\in m(vB)$. For each $u\in X$ record $(a+u,b-u)$. The sum recovers the element, hence the fixed decomposition and $u$. Thus

~~~math
       |mC||X|\le |mB+X|\,|m(vB)-X|
             \le K^m|X|\,|(m+1)(vB)| .
~~~

This uses the symmetry up to translation of $vB$ and proves (5).

### Intersections of shifted intervals

For $0\le l\le w$ the sets $A_w$ and $v^{w-l}A_w$ share the block $v^{w-l}A_l$. Their sum contains $A_{2w-l}$. Therefore

~~~math
                 |mA_l|\,|A_{2w-l}|\le |(m+1)A_w|^2 .                 \tag{6}
~~~

Indeed fix a decomposition $a+b$ for each element of $A_{2w-l}$ in that sum. For every $u\in v^{w-l}(mA_l)$ the pair $(a+u,b-u)$ again determines both choices. The second component ranges in a translate of $v^{w-l}((m+1)A_w)$.

Take $w=2n$. By (5), $\ln|(m+1)C|\le2z+4(m+1)E$. Also $f(2w-l)\ge f(4n)-f(l)$ by subadditivity. With (4), (6) gives the second inequality in (1).

For any $0\le a,b\le2n$ and any fixed $t$, the number of representations

~~~math
                 t=u+v^a w,\qquad u\in A_a,\quad w\in A_b
~~~

is at most $e^{20E}$. Place the two blocks on opposite sides of the boundary at position $2n$ by multiplying by $v^{2n-a}$. Each representation gives a distinct element $v^{2n-a}u$ of

~~~math
            C\cap(T-v^{2n}C),\qquad T=v^{2n-a}t .
~~~

For each element of $A_{4n}=C+v^{2n}C$ fix one decomposition $c+d$ with $c\in C$ and $d\in v^{2n}C$. For each $r$ in the intersection record $(c+r,d-r)$ in $2C\times(v^{2n}(2C)-T)$. This is injective by taking the sum, so the intersection has size at most

~~~math
                   \frac{|2C|^2}{|A_{4n}|}
                     \le e^{2(2z+8E)-(4z-4E)}=e^{20E}.
~~~

Here we used (5) and (4). Counting the pairs over all $t\in A_{a+b}$ gives

~~~math
          0\le f(a)+f(b)-f(a+b)\le20E\qquad(0\le a,b\le2n).            \tag{7}
~~~

Put $g(l)=f(l)-lz/n$. For $0\le2l\le n$ we have $0\le2g(l)-g(2l)\le20E$ by (7) and subadditivity. For $n<2l\le2n$ the two defects at $l+l$ and $n+(2l-n)$ both lie in $[0,20E]$. Subtracting them and using $|g(n)|\le E$ gives $|2g(l)-g(2l-n)|\le21E$. Taking $l$ maximizing $|g|$ on $[0,n]$ proves the first inequality in (1).

## Rotating representatives with a fixed number of ones

Start with any collection of binary words of length $n$ having distinct readings at $v$. Under any fixed cyclic rotation a resulting reading has multiplicity at most $e^{20E}$. To see this, split the rotated word at the join into lengths $h$ and $n-h$. The pair of readings of the two parts determines the original reading by adding them in the original order with the appropriate power of $v$. For a prescribed rotated reading $t$, these pairs are exactly of the form considered just before (7), with $a=h,b=n-h$. This proves the multiplicity bound.

For $l,k$ as in (2) take $j$ a nearest integer to $nk/l$. We have $|j-n/2|\le n/(1000D)$, so (3) supplies at least $e^{z-E}$ distinct readings with exactly $j$ ones. Choose one representative of each. On every such circular word the mean number of ones in a length-$`l`$ window is $lj/n$, within $1/2$ of $k$. Consecutive window counts change by at most one, so some window has count exactly $k$.

At least $e^{z-E}/n$ representatives admit the same rotation placing such a window first. Their rotated readings have at most $|A_{l,k}(v)||A_{n-l}|$ possible values. The multiplicity estimate gives

~~~math
              \ln|A_{l,k}(v)|\ge z-21E-\ln n-f(n-l).
~~~

Now (1) at $n-l$ gives (2).

## Counts away from the middle

Let $1\le l\le n$, $0<k<l$, and put $h=\min(k,l-k)$, $a=\lceil l/(2h)\rceil$. Whenever $4aq\le U$ we have

~~~math
      \boxed{\displaystyle
             \ln |A_{l,k}(x^q)|\ge\frac{lz}{n}-44aE-\ln n .}           \tag{8}
~~~

Set $m=2\lfloor l/(2a)\rfloor$. Use $m/2$ ones among the $m$ positions $0,a,\ldots,(m-1)a$. Complete to $h$ ones using fixed sites elsewhere. Indeed $m/2\le h$ and $h-m/2\le l-m$ since $h\le l/2$ and $m\le l$. Complement if needed. For $m>0$ apply (2) to this progression, with stride $aq$ in place of $q$, so the parameters become $az,aE$. The rounding loss is at most $2az/n\le2aE$ since $s^D\le p$ and $n\ge D$. This proves (8), which also holds for $m=0$ by the same rounding bound.

In particular, along any sequence of these inputs with $D\to\infty$, if $\min(k,n-k)D/n\to\infty$, then

~~~math
                   \ln|A_{n,k}(x)|=(1-o(1))\ln s.
~~~

Indeed $a=o(D)$ and $(D+1)\ln s\ge(1+1/(5D))\ln p$ by the covering test with unit weights. The lower bound on the number of directions implies $\ln n=o((\ln p)/D)$.

## Recovering every length from one integer

With $v=x^q$ form the integer and slope

~~~math
       B_n(v)=\sum_{l=0}^n\binom nl |A_l(v)|,\qquad
       b_n(v)=\ln\left(B_n(v)^{1/n}-1\right).
~~~

The integer counts pairs consisting of a subset of $n$ labels and a distinct reading on the initial interval of that subset's length. Under (4) alone,

~~~math
      \boxed{\displaystyle
        |nb_n(v)-z|\le42E,\qquad
        |f(l)-l b_n(v)|\le63E\quad(0\le l\le n).}                    \tag{9}
~~~

Indeed (1) and the binomial theorem give

~~~math
                |\ln B_n(v)-n\ln(1+e^{z/n})|\le21E .
~~~

Both $b_n(v)$ and $z/n$ are nonnegative since $B_n(v)\ge2^n$ and $z\ge0$. On that half-line the derivative of $u\mapsto\ln(1+e^u)$ is at least $1/2$. This proves the first estimate and (1) gives the second.

For $q=1$, a pair satisfying $\mathcal P_D$ must therefore satisfy the single numerical test

~~~math
     \boxed{\displaystyle
          \frac1D-\frac{43}{D^2}
            \le \frac{n b_n(x)}{\ln p}
            \le\frac1D+\frac{42}{D^2}.}                              \tag{10}
~~~

We used $1/D-1/D^2\le(\ln s)/\ln p\le1/D$ from (3) and injectivity. If for **one** fixed $D\ge816$ there are arbitrarily large bit lengths at which no eligible pair passes (10), the [jump theorem (4)](the-last-independent-dilate-at-a-small-unit.md#a-jump-of-one-slot-with-prescribed-cardinalities) gives $s>p^{1/(3(D+1)^2)}$ at every eligible pair.

Conversely suppose $s\ge p^c$ at every eligible pair for some $c>0$. For $l\ge n/2$ splitting into two blocks gives $s\le |A_l(x)|^2$. Hence $B_n(x)\ge2^{n-1}p^{c/2}$. Since $\ln(1+e^u)\le\ln 2+u$ for $u\ge0$, this gives $n b_n(x)\ge(c/2)\ln p-\ln2$. Thus every sufficiently large fixed $D$ has the stated exclusion for all sufficiently large bit lengths. The estimates above give the finite implication from the average to the individual counts. Excluding the interval (10) for even one fixed $D$ remains open.
