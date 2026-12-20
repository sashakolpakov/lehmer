# An individual upper bound by deleting one bit vector

Let $x_1,\ldots,x_n$ be any list in an abelian group. Put

~~~math
 A=\left\{\sum_i b_i x_i:b_i\in\{0,1\}\right\},\qquad
 g_m=\ln\frac{|(m+1)A|}{|mA|}.
~~~

Here $mA$ uses digits $0,\ldots,m$. The bounds below concern the specified step $m$ with no averaging over adjacent steps.

## A bound from any earlier count

For integers $m\ge2$ and $1\le a\le\lfloor m/2\rfloor$, set

~~~math
 C_{m,a}=2\ln(a!)+(m-2a+1)\ln(a+1).
~~~

Then

~~~math
             \boxed{\displaystyle C_{m,a}\,g_m\le\ln|aA| .}            \tag{1}
~~~

In particular, in an additive group of prime order $p$ and with $n=\lceil\log_2 p\rceil$,

~~~math
           \frac{m\ln m}{n\ln 2}g_m
                    \le 1+O(1/\ln m) .                               \tag{2}
~~~

Indeed at $a=\lfloor m/2\rfloor$ Stirling's formula gives
$C_{m,a}=m(\ln m-1-\ln2)+O(\ln m)$. The estimate applies to the actual whole sets, regardless of whether the minimum expansion over subsets is much smaller. For any fixed $c>1$ and $m=\lfloor cn/\ln n\rfloor$, it gives $|(m+1)A|<2|mA|$ at every sufficiently large input.

For the list of the first $n$ powers of a multiplier of order at least $n$, write $h$ for the infimum of the log Mahler measures of nontorsion algebraic units. At any integers $m=m(n)\to\infty$ with $\ln m=o(n)$,

~~~math
  1-\frac{h}{\ln2}\ \le       \liminf_n\max_{p,x}\frac{m\ln m}{n\ln2}g_m
       \ \le\ \limsup_n\max_{p,x}\frac{m\ln m}{n\ln2}g_m\ \le 1.      \tag{3}
~~~

The first inequality follows from the [minimum expansion theorem (1)](two-disjoint-choices-after-adding-one-copy.md#sharp-thresholds) since the whole set is one allowed subset. Thus the leading constant in (2) is attained if $h=0$.

## Representatives that survive deletion

Fix a real vector $w$ whose coordinates are linearly independent over the rationals. For each sum in $mA$ choose its unique representative $`u\in\{0,\ldots,m\}^n`$ maximizing $w\cdot u$. Write $R_m$ for the chosen vectors. Use the same $w$ for all caps.

If $v\in R_{m+k}$ and $`z\in\{0,\ldots,k\}^n`$ satisfy $`u=v-z\in\{0,\ldots,m\}^n`$, then $u\in R_m$. Indeed adding $z$ to any better representative would improve $v$.

For $u\in R_m$ put $t_i=\min(u_i,m-u_i)$. The digit box $`\prod_i\{0,\ldots,t_i\}`$ maps injectively to the group. Otherwise a nonzero difference $\lambda$ between two equal readings would satisfy $|\lambda_i|\le t_i$. Both $u+\lambda$ and $u-\lambda$ would be feasible representatives of the same sum, and one would improve the linear objective. In particular

~~~math
               \sum_i\ln(1+\min(a,t_i))\le\ln|aA| .                   \tag{4}
~~~

## Choosing the deletion probabilities

For a nondecreasing $f$ on $`\{0,\ldots,m+1\}`$ with $f(0)=0$ and $f(m+1)=1$, start with one unit of mass at each $v\in R_{m+1}$. Independently in each coordinate delete one with probability $f(v_i)$ and otherwise delete zero. The destinations belong to $R_m$. For fixed $u\in R_m$ sum over all possible incoming bit vectors, including those whose sources might be absent. The resulting bound on the mass at $u$ is

~~~math
             \prod_i(1-f(u_i)+f(u_i+1)).
~~~

Thus with $u$ uniform on $R_m$,

~~~math
     \exp(g_m)\le\mathbb E\prod_i(1+f(u_i+1)-f(u_i)).                 \tag{5}
~~~

Put $b_j=1+\min(a,j,m-j)$ for $0\le j\le m$. Define $\tau>0$ by

~~~math
             \sum_{j=0}^m(b_j^\tau-1)=1 .
~~~

The left side is strictly increasing from zero to infinity. Use $f(j+1)-f(j)=b_j^\tau-1$. By (4) each product in (5) is at most $|aA|^\tau$, proving the slightly stronger bound

~~~math
              g_m\le\tau\ln|aA| .
~~~

Since $1\ge\tau\sum_j\ln b_j=\tau C_{m,a}$, this gives (1).

## Many coordinates with independent large digits

There is also a bound involving one subset of the positions. Let $R(a)$ be the largest cardinality of a subset on which all readings with digits $0,\ldots,a$ are distinct. Write $`I_a(u)=\{i:t_i\ge a\}`$. Use constant increments $1/(m+1-2a)$ on $a\le j\le m-a$ and zero increments elsewhere in (5). The injective box gives

~~~math
   \boxed{\displaystyle
      e^{g_m}\le\mathbb E
             \left(1+\frac1{m+1-2a}\right)^{|I_a(u)|}
          \le\left(1+\frac1{m+1-2a}\right)^{R(a)} .}                 \tag{6}
~~~

For example, if $g_m\ge\ln2$ there are at least $(m+1-2a)\ln2$ positions on which the whole digit box is injective. The next assertion concerns typical representatives at one input.

Suppose the group has prime order $p$ of bit length $n$, with $m\to\infty$, $\ln m=o(n)$ and

~~~math
           B=\frac{\ln p}{m\ln m}=O(1),\qquad
                          g_m=(1+o(1))B .
~~~

Set $a=\lfloor m/\ln m\rfloor$, $D=\ln p/\ln m$. For every choice of the linear objective, even varying with the input, a proportion tending to one of the chosen representatives has

~~~math
       |I_a(u)|=(1+o(1))D,\qquad
       \#\{i:0\lt u_i\lt m,\ i\notin I_a(u)\}=o(n).                         \tag{7}
~~~

Indeed put $K=\ln p/\ln(a+1)\sim D$ and $z=\ln(1+1/(m+1-2a))$. Then $|I_a(u)|\le K$ and $Kz\sim B$. Convexity on $[0,K]$ in (6) gives

~~~math
        1\ge\frac{\mathbb E|I_a(u)|}K
                  \ge\frac{e^{g_m}-1}{e^{Kz}-1}=1-o(1).
~~~

The last step also holds when $B$ tends to zero because $Kz$ stays bounded and $g_m/(Kz)\to1$. This proves the first assertion by Markov's inequality applied to $K-|I_a(u)|$. Each extra nonendpoint coordinate costs at least $\ln2$ in (4), giving the second.

In fact only $\exp(o(n))$ patterns of the endpoints outside the exceptional positions in (7) occur among these representatives. More precisely, record $I=I_a(u)$, the set $J$ of the other nonendpoint coordinates, and the values in $`\{0,m\}`$ on their complement. There are $\exp(o(n))$ choices for $I,J$ by (7) since $D=o(n)$. Fix those two sets. For each pattern choose one such $u$. Use all feasible deletions between $0$ and $2a$ independently on $I$, and any one feasible choice on $J$, to pass from cap $m$ to cap $m-2a$. On the other positions keep zero and send $m$ to $m-2a$. In each coordinate of $I$ at least $a+1$ choices are feasible, since the original digit is between $a$ and $m-a$ and $m\ge4a$ eventually. All the resulting vectors belong to $R_{m-2a}$. Different patterns have disjoint sets of destinations. Each pattern therefore occupies at least

~~~math
                     (a+1)^{|I|}=\exp(\ln p-o(n))
~~~

distinct classes among at most $p$. This proves the pattern bound. The argument does not exclude near equality or give a fixed saving for the powers at an individual multiplier.
