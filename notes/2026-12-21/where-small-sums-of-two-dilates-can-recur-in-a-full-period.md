# Where small sums of two dilates can recur in a full period

## A bound on every multiplicative coset

Let $p$ be an $n$-bit prime and let $x$ have order $r\ge n$ in $`\mathbb F_p^\times`$. Use only the first $n$ powers in the sumset

~~~math
 B=\sum_{i=0}^{n-1}\{0,x^i\},\qquad S=\ln|B|,\qquad
 s=S/n,\qquad f(a)=\ln\frac{|B+aB|}{|B|}\quad(a\ne0).
~~~

We work at sufficiently small $s$ and sufficiently large $n$, with absolute constants. Set $L=\ln(1/s)$ and $\eta=(\ln L)/L$. There is an absolute $C$ such that for every $u\ne0$ and $0\le w\le(1-C\eta)S$,

~~~math
 \boxed{\displaystyle
  \frac1r\#\{0\le j\lt r:f(u x^j)\le w\}
         \le \frac{2(1+O(\eta))w+O(s)}{\ln p}.}                      \tag{1}
~~~

In particular, as $s\to0$ all but an $O(s)$ fraction of the powers in **each** coset give $`|B+u x^j B|\ge |B|^{2-C\eta}`$. The fraction in (1) also controls how often a large part of a dilate can fit into a small number of additive copies of $B$. All results hold at every prime, including when $r/n$ is unbounded.

## Separation and the interval starting at zero

We use the [ordinary two-row bounds (2)–(4)](the-abel-bound-for-two-rows-without-a-prefix-condition.md#lifting-the-ordinary-set) and the [common-field theorem (2)](one-field-for-all-the-multipliers-that-lower-the-cost-of-two-rows.md#a-finite-statistic-at-the-full-width). There is a nontorsion algebraic unit $\beta$ reducing to $x$, with

~~~math
 F=\mathbb Q(\beta),\qquad d=[F:\mathbb Q]\ll S/L,\qquad
 H=d h(\beta)=\ln M(\beta)\le(1+O(\eta))s.
~~~

Here $h$ denotes absolute logarithmic Weil height. Indeed the threshold there is $\ln\sqrt2+L/2$ and its single-row cost is $(1+O(\eta))S$. At one fixed prime ideal above $p$, every $a\ne0$ with $f(a)\le(1-C\eta)S$ has a nonzero lift $\ell(a)\in F$ satisfying

~~~math
                         d h(\ell(a))\le A f(a),\qquad A=1+O(\eta).
~~~

Take $A\ge1$. The relative error in this bound is useful even if $w$ is much smaller than $S$.

Put $P=\ln p-d\ln 2$ and $W=A w$. Consider **all** integers $j$ for which $f(u x^j)\le w$. For any two such integers $i,j$ put $`a_i=u x^i`$, $`a_j=u x^j`$. Then either

~~~math
 \begin{aligned}
    \ell(a_j)&=\beta^{j-i}\ell(a_i),\qquad
        |j-i|H\le A(f(a_i)+f(a_j))\le 2W,\qquad\text{or}
    \\ |j-i|H&\ge P-A(f(a_i)+f(a_j))\ge P-2W .
 \end{aligned} \tag{2}
~~~

In the equality case use subadditivity of height under multiplication. Otherwise $`\beta^{j-i}-\ell(a_j)/\ell(a_i)`$ is nonzero and its numerator ideal is divisible by the chosen prime ideal. Thus its height times $d$ is at least $\ln p$. The height inequality for a difference gives the other alternative.

The equality in (2) defines an equivalence relation, by equality of $`\beta^{-j}\ell(a_j)`$. Each class lies in an interval of length $2W/H$ and distinct classes are separated by at least $(P-2W)/H$. Since $`4W<P`$, these intervals taken from the first to the last member of each class do not interlace. Translation by $r$ permutes the classes. If the set is nonempty, let $b$ be the number of class starts in a period and $D$ the sum of their diameters. Counting distances between successive starts round the period gives

~~~math
             D\le 2bW/H,\qquad r\ge D+b(P-2W)/H.
~~~

The number of selected integers in a period is at most $D+b$. Since $P-2W>H$, dividing gives the bound $(2W+H)/P$ for the selected fraction, proving (1). In any interval of fewer than $(P-2W)/H$ consecutive integers, all selected positions belong to a single class.

When $u=1$, compare directly to the lift $1$ of the identity. For every integer $j$ with $`|j|H<P-(1-C\eta)A S`$ we have

~~~math
 \boxed{\displaystyle
           f(x^j)\ge\min\big\{|j|H/A,\ (1-C\eta)S\big\}.}            \tag{3}
~~~

Indeed below the second entry the numerator argument forces $\ell(x^j)=\beta^j$. In particular the whole interval $`A S\le |j|H<P-A S`$ gives log count at least $(2-C\eta)S$ for the sum of the two dilates. This controls shifts beyond the original width without a test on intermediate powers.

## A large part of a dilate inside an additive sum

Write $k\cdot D$ for the sum of $k$ copies of $D$. For $k\ge1$ and $`0<\delta\le1`$, consider the positions $j$ admitting a translate $v$ with

~~~math
              |u x^j B\cap(v+k\cdot(B-B))|\ge\delta |B|.             \tag{4}
~~~

The translate may vary with $j$. Each such position satisfies

~~~math
      f(u x^j)\le \ln(1/\delta)+
                      O\left(S\frac{\ln L+\ln(2k)}L\right).          \tag{5}
~~~

Indeed take $a=u x^j$ and let $D$ be the intersection. Ruzsa's triangle inequality gives

~~~math
                |B+aB|\le |B+D|\,|aB-D|/|D|.
~~~

The first numerator is at most $`|(2k+1)\cdot B|`$ since $-B$ is a translate of $B$. The second is at most $`|2\cdot B|`$. The [support comparison (1) and codimension bound (3)](ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-threshold-for-counting-the-whole-support) give $`\ln|b\cdot B|\le S+O(\eta S+(S/L)\ln b)`$ for every $b\ge1$. This proves (5).

For example, for fixed $k,\delta$ the proportion satisfying (4) is $O(s\ln L/L)$ as $s\to0$, by (1). Here $S\ge\ln n$ since the first $n$ powers are distinct, so $\eta S\to\infty$. More generally one may take $\ln k=o(L)$ and $\ln(1/\delta)=o(S)$ and obtain a proportion $o(s)$. For fixed $k,\delta$, a proportion at least $\epsilon$ forces

~~~math
             s\gg_{k,\delta}
                 \epsilon\,\frac{\ln(1/\epsilon)}
                                      {\ln\ln(1/\epsilon)}
                   \qquad (\epsilon\to0).
~~~

Indeed if $`s<\sqrt\epsilon`$ use $L>\tfrac12\ln(1/\epsilon)$ in the proportion estimate, and otherwise the conclusion already holds.

## Returns of individual powers

There is a separate form for individual residues. Suppose $m,R\ge1$ and count the $j$ with

~~~math
         u x^j=G(x)/J(x),\qquad
         G,J\in\mathbb Z[T],\quad \deg G,\deg J\lt m,\qquad
                            \|G\|_1,\|J\|_1\le R                      \tag{6}
~~~

and nonzero numerator and denominator modulo $p$. Put $V=(m-1)H+d\ln R$. If $`4V<P`$ and $P-2V>H$, their fraction in a period is at most $(2V+H)/P$, with the same separation conclusion as (2) using $V$ in place of $W$.

In fact choose one representation per residue and use $G(\beta)/J(\beta)$ as its lift. Its height times $d$ is at most $V$ by the projective height of the pair. At finite places both entries are integral. At infinity their maximum at $\sigma$ is at most $`R\max(1,|\sigma\beta|)^{m-1}`$. Now the proof of (2) and the count following it apply verbatim.

For this argument we may use **any** nontorsion unit lifting $x$. At every input with $s\to0$, the [degree estimates (5)–(6)](a-totient-obstruction-at-minimizing-multipliers.md#the-degrees-of-all-the-possible-factors) supply one with $H\le(1+o(1))s$ and $d\ll ns^{4/3}/L$. Only those estimates are needed, before the additional assumptions for the totient conclusion. Thus for $m=n$ the fraction in (6) satisfies

~~~math
              \frac1r\#\{0\le j\lt r:\text{(6) holds}\}
                      \ll s+\frac{s^{4/3}\ln R}L.                     \tag{7}
~~~

Indeed when $4V\ge P$ the right side is bounded below by an absolute constant. When $`4V<P`$, the condition $P-2V>H$ is automatic at large $n$.

In particular, take $R=kn$. This includes each $u x^j\in k\cdot(B-B)$ and ratios of two nonzero elements in that set. For fixed $a>0$ and $1\le k\le n^a$, if such ratios contain at least a fixed $\epsilon>0$ fraction of any coset of the powers then

~~~math
                   \ln|B|\gg_{a,\epsilon}
                        n\left(\frac{\ln\ln n}{\ln n}\right)^{3/4}.
~~~

Indeed either $s\ge(\ln n)^{-1/2}$, which suffices, or $L\ge\tfrac12\ln\ln n$ in (7). In the latter case a positive fraction forces $`s^{4/3}\gg_{a,\epsilon} L/\ln n`$. Single residues still incur a cost $d\ln(kn)$, which can exceed $\ln p$ in the available degree bound. None of these inequalities ensures a positive proportion of returns at a general multiplier.

## A quadratic bound from products of the selected lifts

Put

~~~math
             D_n=\frac{(\ln n)^3}{(\ln\ln n)^2}.
~~~

Let $N$ count the positions in (1) in one period. Then

~~~math
       \boxed{\displaystyle
           \frac Nr\ll \frac{W(W+H)}{P^2}+\frac{(W+H)D_n}{r}.}       \tag{8}
~~~

In particular, for $`r\ge nD_n/s`$ the proportion in (1) is $O(s^2)$ at **every** indicated threshold. For (6), (8) holds with $W=V$ when $`4V<P`$, using the small lift with $d\le n$ and $H\le1$ above.

The two terms correspond to alternatives for the lifts. If two selected lifts have ratio multiplicatively independent of $\beta$, the first term alone suffices, and

~~~math
                  r\gg\frac{P^2}{WH}.                               \tag{9}
~~~

For the returns in (1) this would force $s\gg\sqrt{n/r}$. Otherwise all selected lifts lie in one translate of the group generated by the roots of unity of $F$ and a single unit, and the second term suffices.

To prove this, use just the facts that the chosen lifts $`z_j`$ reduce to $u x^j$ at a common prime and satisfy $`d h(z_j)\le W`$. Take $`0\le j<r`$ and omit the unselected positions. Assume $N>0$. Denote the set of classes of these lifts in $F^\times/\langle\beta\rangle$ by $U$. Each class has at most $1+2W/H$ positions. Indeed write the lifts of a class as $`z\beta^{t_j}`$. The integers $`t_j`$ are distinct by reduction, and $`|t_i-t_j|H\le2W`$ by the height of the ratio. Thus

~~~math
                    N\le (1+2W/H)|U|.                               \tag{10}
~~~

Suppose first that $W>0$. Put $`q=\max\{1,\lfloor P/(8W)\rfloor\}`$, so $q\gg P/W$ and $`2qW<P/2`$ since $`4W<P`$. Let $U^q$ denote the set of products of exactly $q$ elements of $U$, allowing repetitions. Choose one product of $q$ lifts as representative $z$ of each such class. All the numbers

~~~math
                      z\beta^t,\qquad 0\le t\le\lfloor P/(3H)\rfloor
~~~

have distinct reductions. In fact equality of two reductions would give $\beta^{t-t'}=z'/z$ modulo the chosen prime. As in (2), failure of algebraic equality would imply

~~~math
                 P\le |t-t'|H+d h(z'/z)\le P/3+2qW\lt P.
~~~

Algebraic equality forces the same class, hence the same chosen representative and the same exponent. The reductions all lie in $u^q\langle x\rangle$, so

~~~math
                     |U^q|\le 3rH/P.                                \tag{11}
~~~

If a pair of lifts has ratio multiplicatively independent of $\beta$, its class in the quotient has infinite order. The finitely generated subgroup generated by $U$ therefore admits a homomorphism to $\mathbb Z$ nonconstant on $U$, by the structure theorem for finitely generated abelian groups. Take $a,b\in U$ at the minimum and maximum of this homomorphism. The $q$ translates

~~~math
                     Ua^{q-1-i}b^i,\qquad 0\le i\lt q,
~~~

lie in $U^q$. Their images lie in consecutive intervals that touch only at their endpoints. Each intersection of adjacent translates has size at most the smaller of the two extreme fiber sizes on $U$, hence at most $`|U|/2`$. We obtain $`|U^q|\ge q|U|/2`$. With (10) and (11) this proves the first term of (8), and $`|U|\ge2`$ gives (9).

It remains to consider the case when every ratio is multiplicatively dependent with $\beta$. Let $\mu$ be the roots of unity in $F$ and $`b=|\mu|`$. Write $\beta=\xi\theta^k$ with $\xi\in\mu$, $k\ge1$ and $\theta$ a unit primitive on the line of $\beta$ in the free abelian group of units modulo $\mu$. Each ratio has a nonzero power equal to a power of $\beta$, so is a unit and lies in $\mu\langle\theta\rangle$. Fixing one selected lift, all others are therefore in its translate of this group. The quotient of this group by $\langle\beta\rangle$ has size $kb$, so $`|U|\le kb`$.

For clarity, the [relative height estimate (1)](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) applies to $\theta$ since its log measure is at most $d h(\theta)=H/k\le1$. Its degree $e$ over $\mathbb Q^{\rm ab}$ is at most $[F:\mathbb Q(\mu)]=d/\varphi(b)$. As $e\le d\le n$, that estimate gives

~~~math
       \frac Hk=d h(\theta)\gg
           \frac d e\left(\frac{\ln\ln(5e)}{\ln(2e)}\right)^3
         \gg \varphi(b)\left(\frac{\ln\ln n}{\ln n}\right)^3 .
~~~

Here the function of $e$ is eventually decreasing and has a positive lower bound on each fixed initial interval. In particular $b\le2\varphi(b)^2\ll(\ln n)^6$. Also $`b/\varphi(b)\le1+\log_2 b`$, by using $`p_i\ge i+1`$ for the ordered distinct prime divisors of $b$ in the product for this ratio. Thus $`kb/H\ll D_n`$. Applying (10) proves the second term of (8).

When $W=0$ every lift has height zero, so only the last case is possible. For (1) there are no selected positions at $w=0$, since $B+aB$ contains $B$ and $B+a$ for $a\ne0$, and no such translation preserves the nonempty proper set $B$ in a group of prime order. For (6), $V=0$ means $m=R=1$. The possible residues are $1,-1$, giving at most two positions, and the second term of (8) still applies.

For example, at $r\ge n(\ln n)^7$ and fixed $k,\delta$ the proportion in (4) is $`O_{k,\delta}((s\eta)^2)`$. Indeed the same relative height bound for $\beta$ gives $s\gg H\gg(\ln\ln n/\ln n)^3$, so $`D_n/(\ln n)^7\ll s\eta`$. By (5) one can use $`W\ll_{k,\delta}\eta S`$ in (8) for sufficiently small $s$ and sufficiently large $n$. Consequently a proportion at least $\epsilon$ in this order range forces

~~~math
               s\gg_{k,\delta}
                 \sqrt\epsilon\,\frac{\ln(1/\epsilon)}
                                      {\ln\ln(1/\epsilon)}
                       \qquad (\epsilon\to0).
~~~

If $`s<\epsilon^{1/4}`$ use $L>\tfrac14\ln(1/\epsilon)$ in the proportion estimate. Otherwise the conclusion already holds. This implication still needs a lower bound on the proportion of returns to yield an absolute growth rate.
