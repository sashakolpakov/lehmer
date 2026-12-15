# A finite polynomial list for small sums of dilates in prime fields

For each fixed $K\ge1$ there are a constant $T_K$ and a finite list $\mathcal F_K$ of primitive irreducible integer polynomials with the following property. In a prime field, if $y\ne0$ and even one set $A$ satisfies

~~~math
        T_K\le m=|A|\le p/T_K,\qquad |A+yA|\le Km ,
~~~

then $F(y)=0$ modulo $p$ for some $F\in\mathcal F_K$. Both the degrees and the coefficients are bounded in terms of $K$ alone. In particular the number of slopes admitting any such set is at most $\sum_{F\in\mathcal F_K}\deg F$ at each prime, simultaneously over all the set sizes. The set need not be made from powers of $y$, and no signed relation at $y$ is assumed. The earlier two-relation estimate applied to binary multipliers gave smaller quantitative constants when a signed relation was available. [Earlier every-size bound](a-dilate-expansion-bound-at-every-set-size-for-slow-binary-multipliers.md)

Existence at any one of these sizes implies existence at every sufficiently sparse prescribed size with a changed expansion constant. For each $1\le m'\le \delta_K p$, there is a set of exactly $m'$ elements with mixed sumset of size at most $K' m'$, where $K',\delta_K>0$ depend only on $K$. The argument at the end constructs the set from the polynomial alone.

## A progression containing the domain and its image

Write $S=A\cup yA$. Plünnecke–Ruzsa with base $yA$ gives $|A+A|\le K^2m$. Thus $|S+S|\le (2K^2+K)m\le3K^2|S|$. By Green and Ruzsa, $S$ lies in a translate of a proper coset progression of rank at most $R$ and size at most $f(3K^2)|S|$, with $R,f(3K^2)$ depending only on $K$. Center the parameter intervals at integers and enlarge each even-length interval by one point to make it symmetric. The resulting symmetric coset progression $Q$ contains both $A$ and $yA$ up to translations, and has size at most $C_0 m$ for $C_0=\lceil 2^{R+1}f(3K^2)\rceil$. An enlargement can initially lose properness. [Green and Ruzsa, Theorem 1.1](https://arxiv.org/pdf/math/0505198#page=2)

During the construction maintain a subset $A'\subseteq A$ with $A'$ and $yA'$ in possibly different translates of the same symmetric coset progression $Q$. At stage $i$ require $|Q|\le C_i |A'|$ and $|A'|\ge m/L_i$, with $L_0=1$. Here $|Q|$ denotes the cardinality of the image. For integer $t$, a $t$-proper progression has unique parameter representations on the box with each radius multiplied by $t$, including the subgroup coordinate.

Take an integer $J_R\ge1$ large enough for the rank-at-most-$`R`$ size factor in Tao and Vu's Corollary 1.18. A symmetric coset progression of rank $r\le R$ sits inside a $t$-proper symmetric coset progression of size at most $J_R t^R|Q|$. If the original progression fails $t$-properness and $r\ge1$, the new rank can be chosen strictly smaller. Indeed the corollary guarantees that drop as soon as the original progression fails properness on the box expanded by $r^{3r/2}t$, which includes the $t$-box. [Tao and Vu, Corollary 1.18](https://arxiv.org/pdf/math/0701005#page=7)

The following recursion is sufficient, with $R\ge1$ an integer bound and $0\le i<R$:

~~~math
 \begin{split}
 t_i&=1+2(R+1)!C_i,
 \ W_i&=2C_i+2,
 \ C_{i+1}&=C_i\max(J_R t_i^R,W_i^2),
 \ L_{i+1}&=L_i W_i^2 .
 \end{split}
~~~

Use the same formula for $t_R,W_R$ if needed. Take $T_K>2 C_R+(4R+2)L_R+2$ and enlarge it for the finite-list construction below. Then every maintained or replacement progression is smaller than $p$, so its subgroup is trivial, and every maintained $A'$ has size at least $4R+2$. If the progression fails $t_i$-properness, replace it by the smaller-rank progression just obtained and keep $A'$. Otherwise the parameter box is proper. If some side has length at most $W_i$, retain one joint choice of the coordinates on that side for $a$ and $ya$, losing at most a factor $W_i^2$ of $A'$. Dropping the fixed side then puts both sets in translates of the same lower-rank box. Both procedures respect the recursion. Rank zero is impossible since the remaining subgroup is trivial and $|A'|>1$. Thus after at most $R$ rank reductions there is a stopping stage with a $t$-proper box of rank $r\ge1$, all lengths $w_j>2C+2$, $|Q|\le C|A'|$, and $t>2C(r+1)!$, where $C=C_i$.

## The graph in integer coordinates

Let $g_1,\ldots,g_r$ be the steps of the final box. Use its parameter coordinates in the separate translates to write $u(a)$ for $a$ and $v(a)$ for $ya$. Form

~~~math
          \Gamma=\{(u(a),v(a)):a\in A'\}\subseteq\mathbb Z^{2r}.
~~~

The projection of $t\Gamma$ to its first $r$ coordinates is injective. Equality of the first sums gives equal sums of the corresponding field elements. Multiplication by $y$ gives equal second sums in the field, and then $t$-properness makes the second integer sums equal. The fixed translations cancel because both expressions have exactly $t$ terms. In particular

~~~math
                 |t\Gamma|\le\prod_{j=1}^r(t(w_j-1)+1)
                             \le t^r |Q|\le C t^r |\Gamma|.
~~~

If $s$ is the real affine dimension of $\Gamma$, the Matolcsi–Ruzsa sumset bound gives

~~~math
          |t\Gamma|\ge \binom{s+t-1}{s}
                    \left(|\Gamma|-\frac{(t-1)s}{t}\right).
~~~

Here $s\le2r$ and $|\Gamma|\ge4R+2$. For $s\ge r+1$ the right side is at least $|\Gamma|t^{r+1}/(2(r+1)!)$, contradicting the choice of $t$. Hence $s\le r$. [Matolcsi and Ruzsa, Theorem 1.5](https://arxiv.org/pdf/0810.1485#page=2)

The first projection spans the full affine space $\mathbb R^r$. In each coordinate direction $j$, some parallel line contains at least $w_j/C$ first projections by averaging the occupancies of the $|Q|/w_j$ lines. Two such points yield a pure nonzero difference in that direction. Thus $s=r$ and the affine span of $\Gamma$ is the graph of a rational affine map with linear part $M$. Rationality follows since the points determining the map are integral.

On the same coordinate line some two consecutive occupied sites differ by an integer $h_j\le2C$, since its occupancy minus one is at least $w_j/(2C)$. Therefore $h_j M_{ij}$ is an integer for every $i$. The two extreme sites on that line are separated by at least $w_j/(2C)$; their output difference fits in the second box. This gives

~~~math
                    |M_{ij}|\le 2C\,w_i/w_j .
~~~

With $D=\mathop{\rm lcm}(1,\ldots,2C)$ the matrix $DM$ is integral. The same consecutive pair shows in the field that $y h_j g_j=\sum_i g_i h_j M_{ij}$. All the denominators are invertible since $p>2C$. Consequently the nonzero step row $g$ satisfies $g(yI-M)=0$ modulo $p$. It follows that $\det(DYI-DM)$ is a nonzero integer polynomial whose reduction vanishes at $y$. Its leading coefficient $D^r$ is invertible at $p$.

Each coefficient is bounded independently of the box lengths. Indeed the order-$`j`$ principal minors in the characteristic polynomial of $M$ are bounded by $j!(2C)^j$: in each permutation product the ratios of side lengths cancel. Multiplication by $D^r$ gives a uniform coefficient bound. For example take

~~~math
  D_* = \mathop{\rm lcm}(1,\ldots,2C_R),\qquad
  H_* = D_*^R\, 2^R R!(2C_R)^R .
~~~

Factor every nonzero integer polynomial of degree at most $R$ and coefficient magnitudes at most $`H_*`$. The primitive irreducible factors, taken once with positive leading coefficient, form the promised finite list. In the polynomial obtained from $M$, no factor of the integer content is divisible by $p$ since the leading coefficient is invertible. At least one listed factor must vanish at $y$. Every primitive factor has nonzero reduction and hence at most its degree in roots at every prime.

## A witness of any prescribed size

Fix a list member $F$ of degree $b\ge1$ with coefficients $f_0,\ldots,f_b$ and $F(y)=0$ in the field. Increase $T_K$ beyond all absolute leading coefficients. Put $L=\lceil (m')^{1/b}\rceil$ and consider the evaluations at $y$ of the integer polynomials of degree below $b$ with all coefficients in $[0,L-1]$. Two different evaluations could coincide only if $p$ divided the nonzero resultant of $F$ and their difference $U$. Irreducibility gives nonvanishing over the rationals, and

~~~math
   |\mathop{\rm Res}(F,U)|\le (bL)^b M(F)^{b-1},
   \qquad M(F)=|f_b|\prod_{F(\alpha)=0}\max(1,|\alpha|).
~~~

As $L^b\le2^b m'$, a sufficiently small $\delta_K$ puts this bound below $p$ simultaneously for all list members when $m'\le\delta_K p$. Thus the full box has $L^b\ge m'$ distinct values. In its sum with its $y$-dilate, multiply every element by $f_b$ and eliminate the $y^b$ term using $F(y)=0$. Each of the $b$ resulting coefficients ranges in $[-c_F L,c_F L]$, for instance with $c_F=2|f_b|+\max_j|f_j|$. The mixed count is at most $(2c_F L+1)^b\ll_F m'$. Any $m'$ elements of the original box give the asserted witness. This constructs the converse with a possibly larger expansion constant. Proving a uniform binary exponent on the multipliers that escape all the low-expansion witnesses remains open.
