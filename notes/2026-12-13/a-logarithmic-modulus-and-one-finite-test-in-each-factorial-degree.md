# One finite binary subset-sum test in each factorial degree

For $j\ge2$ put $D=j!$. Fix a positive integer $C$ and take the first $m=1+\lfloor C D\log_2 j\rfloor$ powers of $T$, starting at $1$. For each subset of those powers, add them and take the remainder modulo a monic irreducible integer polynomial $f$ of degree $D$ with constant coefficient $\pm1$ and no root of unity. Record its $D$ integer coefficients. The row passes if for **every** such $f$, two *different coefficient vectors* become identical modulo $j$.

**The open question is whether one $C$ makes infinitely many rows pass.** An eventual bound gives the same existence question. This is equivalent to asking for a fixed positive fraction in the weighted subset-sum problem for prime cyclic groups. At degree $D=j!$ the target width is $O(D\ln\ln D)$. Each row is a finite decision problem. More generally, the modulus can increase as slowly as prescribed. [Weighted problem and its connection to binary sums](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md) · [Earlier test at exponential modulus](the-first-extra-binary-equality-modulo-an-integer.md#bounds-at-every-modulus)

## Why each row is finite

There are $2^m>j^D$ words. If all their equalities modulo $j$ already hold in the integer remainders, some pair must have equal integer remainders. Its difference is a nonzero polynomial $G$ of degree below $m$ with coefficients in $`\{-1,0,1\}`$, and $f$ divides $G$ in $\mathbb Z[T]$. Enumerate those $G$, factor them, and retain the distinct monic, irreducible, noncyclotomic unit factors of degree $D$. For each retained factor form the integer remainder vectors of all words and compare the number of distinct vectors before and after reduction modulo $j$. A strict decrease certifies success for that factor. Every factor outside the finite list passes by the counting argument. This gives termination, with no assertion of practical running time.

For example the row $j=3$ has degree six. At modulus three the first extra equality occurs by width ten for every eligible polynomial of degree six, and this bound is attained by $T^6-T^3-1$. Its reduction modulo two is the ninth cyclotomic polynomial, irreducible there because two has order six modulo nine. Its positive root exceeds one. The exact modulus-three formula applies with smallest support gap three. Since $1+\lfloor6\log_2 3\rfloor=10$, this row passes even with $C=1$. [Exact calculation at modulus three](the-first-extra-binary-equality-modulo-an-integer.md#the-first-equality-at-two-and-three)

There is a small explicit failure at $C=1$. Let $\phi^2=\phi+1$ with $\phi>1$. For its first six positions there are 33 distinct integer sums and 33 distinct reductions modulo seven. At the seventh position the counts become 54 and 47. These counts follow by starting at $`A=\{(0,0)\}`$, adjoining $A+v$ at each step, and updating the power vector by $(a,b)\mapsto(b,a+b)$ starting at $(1,0)$. For instance $1$ and $\phi+\phi^5+\phi^6$ have vectors $(1,0)$ and $(8,14)$. Thus $r_\phi(7)=7$. The class of $\phi$ among the units of its field modulo roots of unity is indivisible. A proper root up to sign would have absolute value $y$ strictly between $1$ and $\phi$ in the real embedding. Its trace in absolute value would be either $y-1/y$ strictly between zero and one or $y+1/y$ strictly between two and $\sqrt5$, both impossible. The degree argument below therefore applies to $\alpha^{2520}=\phi$. At $j=7$ the degree is $5040$ and the first extra equality has width $1+2520(7-1)=15121$. The row at $C=1$ allows only $14150$ sites.

## The quantitative implication in both directions

Let $H(\beta)=\sum_\sigma\max(0,\ln|\sigma\beta|)$ for a nontorsion algebraic unit $\beta$, with the sum over the embeddings of $\mathbb Q(\beta)$. If all sufficiently late rows pass at $C$, then **every** such unit satisfies
```math
                         H(\beta)\ge (\ln 2)/C.                         \tag{1}
```
If one unit violates (1), every sufficiently late factorial row fails at that same $C$. Conversely, a uniform positive bound $H(\beta)\ge h$ makes all rows pass with $C=\lceil(\ln2)/I(h)\rceil$, where $`I(h)=u\mathop{\mathrm{arctanh}}(u)-h>0`$ and $u=\sqrt{1-e^{-2h}}$. The two implications establish equivalence for the existence of a constant.

To prove this, denote the first width with an extra equality modulo $q$ by $r_\beta(q)$. In degree $b$ the support bound and the norm of a nonzero signed word in $q\mathbb Z[\beta]$ give
```math
  b\ln q\le (r_\beta(q)-1)H(\beta)+b\ln r_\beta(q),\qquad
  r_\beta(q)-1\le b\ln q/I(H(\beta)).                                \tag{2}
```
The upper bound and monotonicity of $I$ give the stated converse. The term $\ln r_\beta(q)$ in the lower bound can overwhelm $\ln j$ if one directly sets $b=j!$. To use that inequality, we first hold a source degree fixed. [Proof of both inequalities](the-first-extra-binary-equality-modulo-an-integer.md#bounds-at-every-modulus)

In $K=\mathbb Q(\beta)$ choose the largest $t\ge1$ for which $\beta=\zeta\gamma^t$, with $\zeta$ a root of unity in $K$ and $\gamma$ a unit in $K$. This largest integer exists. Each such $\gamma$ has bounded degree and measure, hence belongs to a finite list, and its positive logarithmic height determines $t$. Put $E=\mathbb Q(\gamma)$ and $e=[E:\mathbb Q]$. Comparing the moduli over the embeddings of $K$ gives $H(\gamma)=eH(\beta)/(t[K:\mathbb Q])\le H(\beta)$. The class of $\gamma$ in the units of $E$ modulo roots of unity is indivisible by every integer greater than one, by maximality of $t$.

For every $s\ge1$, a root $\alpha$ of $T^s-\gamma$ has degree exactly $s$ over $E$. Indeed, put $v=[E(\alpha):E]\le s$ and take the relative norm. In the torsion-free group of units of $E$ modulo roots of unity this gives $s[N\alpha]=v[\gamma]$, in additive notation. Cancel $\gcd(s,v)$. Bézout's identity then makes $[\gamma]$ divisible by $s/\gcd(s,v)$, so $s\mid v$. This proves the degree claim for every $s$, including composite $s$.

The order $\mathbb Z[\alpha]$ is the direct sum of $\alpha^i\mathbb Z[\gamma]$ for $0\le i<s$. Grouping the powers by index modulo $s$ proves spanning, and the relative degree proves independence. This direct sum survives reduction modulo every $q$. A new equality requires a new equality in at least one of these classes, and a witness in the first class suffices. Hence
```math
                          r_\alpha(q)-1=s(r_\gamma(q)-1).               \tag{3}
```

For $j\ge e$, take $s=j!/e$ and $q=j$. The unit $\alpha$ has degree exactly $j!$. If this row passes then (3) gives $r_\gamma(j)\le 1+C e\log_2 j$. By the first inequality of (2),
```math
              \ln j\le C H(\gamma)\log_2 j
                         +\ln(1+C e\log_2 j).                           \tag{4}
```
Here $e$ is fixed. If $H(\beta)<(\ln2)/C$, the right side is smaller than the left for every sufficiently large $j$. Conversely, passage along even one unbounded subsequence of factorial rows forces (1) for this $\beta$. The known degree-ten example therefore rules out $C<4.26926$ even on this sparse schedule. Whether some positive integer $C$ works remains open. [The degree-ten example and its measure](the-first-extra-binary-equality-modulo-an-integer.md#the-first-possible-integer-quadratic-constant)

The proof allows any sequence of pairs $(D_i,q_i)$ such that for each fixed $e$ the moduli $q_i$ are unbounded along indices with $e\mid D_i$. An eventual uniform bound $r_f(q_i)-1\le C D_i\log_2 q_i$ on that schedule again forces (1). For example one can use $D_j=j!$ and any integers $q_j\to\infty$, however slowly. This also permits prime moduli throughout. For a single fixed $q$ the estimate $r_f(q)\le(q-1)d$ for $q\ge3$, and $r_f(2)=d+1$, already give a linear width in every degree. Uniformity as the modulus grows is the outstanding requirement.

## What the constant five would give at the original prime

At $C=5$, infinitely many passing factorial rows would guarantee more than $31a/1000$ positions with **all subset sums distinct** at every sufficiently large prime $p$ and every multiplier of order at least $n=\lceil\log_2 p\rceil$, where $a=\lfloor\log_2 n\rfloor$. In particular the same positions pass the weighted cap. Conversely, a single eligible prime-field input in the range of the lifting lemma with no such selection forces every sufficiently late factorial row to fail at five.

Indeed if a relation occurs at the prime, all binary equalities on these $a$ sites are exactly those of one nontorsion unit. In the absence of a relation all $a$ positions work. For the lift, put $h=(399/400)(\ln2)/5$. If its logarithmic measure is at least $h$, the four-class Gaussian inequality gives at least $\exp(a(h-1109/10^9))$ distinct sums. For each sum keep its lexicographically first binary word. Any set of coordinates shattered by this family has all subset sums distinct. Otherwise the larger of two equal patterns on those coordinates could be replaced by the smaller in a word realizing it, keeping its other coordinates fixed. If no shattered set has size greater than $ta$, with $t=31/1000$, the Sauer–Shelah inequality bounds the family's size by $\sum_{i\le ta}\binom ai\le [t^{-t}(1-t)^{-(1-t)}]^a$. This base is strictly smaller than $\exp(h-1109/10^9)$. Two integer comparisons certify the strictness, with $R=114825/100000$:
```math
              1000^{1000}\lt R^{1000}31^{31}969^{969},\qquad
              R^{2000}<2^{399}(1-2000\cdot1109/10^9).
```
Thus absence of the stated selection implies a lift with $H<h$, and its degree is at most $a$. The extracted degree $e$ in (4) is also at most $a$. Consequently the same input rules out **each** row $j\ge\max(2,a)$ satisfying
```math
                          j^{1/400} > 1+5a\log_2 j .
```
In particular a passing row at $j=\lceil a^{401}\rceil$ guarantees the stated selection simultaneously for all eligible inputs of width at most $a$ in the lifting range, for sufficiently large $a$. The missing proof at five would work uniformly over all eligible polynomials in infinitely many rows. [Exact prime-field lifting](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime) · [Gaussian estimate at the stated measure](the-measure-window-for-a-first-extra-equality-after-five-degree-squares.md#an-estimate-with-an-exponentially-small-loss)
