# Many disjoint realizations of the same zero paths

## A necessary structure at a large two-block loss

At length $n$, take any winner for the minimum number of binary readings at an $n^3$-bit prime $p$ among multipliers $x$ of order at least $n^3$. Use

~~~math
    A_v=\sum_{0\le j\lt v}\{0,x^j\},\qquad S_v=\ln|A_v|,\qquad
    S=S_n,\quad s=S/n,\quad Z=2S-S_{2n}.
~~~

Use integer sites throughout, allowing negative exponents. For a list of sites $I$ let $A(I)$ denote its binary readings, $C(I)=A(I)-A(I)$ its ternary readings, and put $`C_v=A_v-A_v`$.

There is an absolute $\kappa>0$ with the following property, for all sufficiently small $s$. Assume

~~~math
          Z\ge s^\kappa S,\qquad
          r=\lfloor s^{-\kappa}\rfloor,\qquad h=\lfloor n s^{1/8}\rfloor.
~~~

Choose **any** list of at most $r$ allowed delays $\mathcal U\subseteq[-h,h]$. There is a set $B$ in the prime cycle with

~~~math
                   0\in B,\qquad \ln|B|\ge (1-O(s^\kappa))Z,           \tag{1}
~~~

and $r$ pairs of lists of at most $O(n s^{1/3})$ sites each, with

~~~math
  I_j^-\subseteq[-n-3h,-2h),\qquad I_j^+\subseteq[2h,n+3h),\qquad
       B\subseteq C(I_j^-)\cap C(I_j^+)\qquad(1\le j\le r).
~~~

All $2r$ lists are pairwise disjoint. They remain disjoint on translating each pair by any independently chosen $`u_j\in\mathcal U\cup\{0\}`$. In particular, for **all** such choices,

~~~math
 \boxed{\displaystyle
          \sum_{j=1}^r x^{u_j}(B\cup(-B))
           \ \subseteq\ x^{-n-4h} C_{n+3h}\cap x^h C_{n+3h}.}          \tag{2}
~~~

Every single sum here has ternary coefficients on either side of the gap. The right side is $x^h$ times the [zero-path set](a-greedy-code-and-the-zero-paths-at-one-cut.md#the-packing-and-the-two-state-counts) for blocks of length $n+3h$ and gap $2h$. It has log size at most $(1+O(s^\kappa))Z$. The same capacities work even if all $`u_j`$ are equal. In particular all sums of $r$ members of $B\cup(-B)$ fit with the original ternary alphabet.

## Loss on erasing sites of a sparse word

Use the [weighted binary selection (8)](keeping-the-ordinary-count-on-a-sparse-binary-subset.md#a-weighted-choice-closer-to-the-square-root) with exponent $1/3$. There is a list $I\subseteq[0,n)$ of size $m\ll n s^{1/3}$ satisfying $`S-\ln|A(I)|\ll s^\delta Z`$ for some absolute $\delta>0$.

Assign nonnegative costs $`c_i`$ to these $m$ sites, with total $`\ln|A(I)|`$, such that for every $E\subseteq I$,

~~~math
                \ln|A(I\setminus E)|\ge\ln|A(I)|-\sum_{i\in E}c_i.    \tag{3}
~~~

Indeed select a uniformly random distinct reading and use its lexicographically first representative. Take $`c_i`$ to be the entropy of bit $i$ conditioned on all preceding bits. On keeping any subset of positions its representative is still lexicographically first for the partial reading there, since an improvement would give one in the full word. Its entropy therefore equals that of its partial reading. The chain rule and dropping conditioning give (3).

Choose $2r$ integers $`a_j^-,a_j^+`$ independently and uniformly in $[2h,3h]$. Take the initial negative and positive lists to be $`I-n-a_j^-`$ and $`I+a_j^+`$, respectively. Erase from each list every site that could meet another list under any allowed pair of translations, including zero. For a fixed site and a different list on the same side, after conditioning on its own offset, the probability of a meeting for one pair of translations is at most $m/(h+1)$. The opposite sides never meet. By (3) the expected **sum** of the log losses due to all erasures is at most

~~~math
                O\left(\frac{r^4 m S}{h+1}\right)
                   \ll r^4 s^{5/24} S.
~~~

Choose a realization no worse than this bound, and call the remaining lists $`I_j^\pm`$. Their total deficit satisfies

~~~math
         \sum_{j,\pm}\big(S-\ln |A(I_j^\pm)|\big)
                   \ll r s^\delta Z+r^4 s^{5/24} S .                 \tag{4}
~~~

## Finding the same states on all lists

Put $a=n+4h$, $`D=x^{-a}C_a\cap C_a`$, and define the scale
$E=s^\rho Z+hs$ for a sufficiently small absolute $\rho>0$. We use

~~~math
      S_a\le S+O(E),\qquad S_{2a}\le S_{2n}+O(E),\qquad
                          \ln|D-D|\le Z+O(E).                        \tag{5}
~~~

For the first two estimates use the [approximate chord inequality](a-greedy-code-and-the-zero-paths-at-one-cut.md#a-slope-away-from-the-exceptional-lengths) on the interval from $n$ through $4n$, whose error is $O(s^\rho Z)$ by (2) there. This inequality uses only covering and doubling, with no hypothesis on later minima. The chord from $n$ to $2a$ evaluated at $2n$ gives the second estimate since $`S_{2n}-S\le S`$. For the first one can use the [supporting line (1)](a-supporting-line-at-every-ordinary-minimum.md#one-slope-for-all-lengths-and-alphabets) with slope at most $s+O(s^\rho Z/n)$. Finally $a\le2n$ for small $s$ and the [overlap bound (7)](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition) with two summands gives $`\ln|D-D|\le2S_a-S_{2a}+O(s^\rho Z)`$, since $D$ is symmetric. Now use $`S_{2a}\ge S_{2n}`$.

For each $j$ take a largest fiber of the addition map on $`A(I_j^-)\times A(I_j^+)`$. Let $`B_j`$ be its set of positive-side values translated by one of them so as to contain zero. Within this fiber either coordinate determines the other. In particular $`B_j\subseteq D`$ and every difference from $`B_j`$ has a ternary representation on **each** of $`I_j^-, I_j^+`$. All outputs of the addition map belong to $`x^{-a}A_{2a}`$. Hence (4) and (5) give

~~~math
           \sum_j\ln|B_j|\ge rZ-O(r E+r s^\delta Z+r^4 s^{5/24} S).
~~~

On $`\prod_j B_j`$ map $`(z_1,\ldots,z_r)`$ to $`(z_2-z_1,\ldots,z_r-z_1)`$. Its log image size is at most $(r-1)(Z+O(E))$ by (5). Take a largest fiber and subtract one fixed tuple in that fiber. The differences are constant across all coordinates. Their common values form a set $B$ with

~~~math
          \ln |B|\ge Z-O(r E+r s^\delta Z+r^4 s^{5/24} S).
~~~

Take $`10\kappa<\min(\delta,\rho,1/8)`$. Using $Z\ge s^\kappa S$ gives (1). Each member of $B$ is a difference from every $`B_j`$, so the asserted supports work. Translating the two representations for each chosen term and summing proves (2) by disjointness. The right side of (2) is contained in $D$, whose log size is bounded by (5).

## Consequence at a fractional decrease

Let $r(v)$ be the minimum log count per site and suppose
$r(n/2)\ge(1+\eta)r(n)$ at an even length $n$ for fixed $\eta>0$. The [prefix bound (4)](a-supporting-line-at-every-ordinary-minimum.md#one-slope-for-all-lengths-and-alphabets) yields

~~~math
          \eta S\le 2S_{n/2}-S\le(1+o(1))Z .
~~~

Thus (1)–(2) are necessary at **every** new winner at such a decrease once $s$ is small. For each delay list the same construction supplies a set of log size at least $(\eta-o(1))S$. This does not exclude such decreases or control their total weight.
