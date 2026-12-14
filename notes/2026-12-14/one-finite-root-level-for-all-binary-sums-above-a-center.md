# One finite root level for all binary sums above a center

Fix a nontorsion algebraic unit $\gamma$. For any $x$ let $Y_t(x)$ be the number of distinct binary sums on $1,x,\ldots,x^{t-1}$, with $Y_0(x)=1$. The following integer controls every radical index above $\gamma$ and every word length. Set $K=\mathbb Q(\gamma)$, let $w$ be the number of roots of unity in $K$, and let $m$ be the greatest common divisor of the coordinates of $\gamma$ in any basis of the free unit group $\mathcal O_K^\times/\mu(K)$. Put $C=mw$. All of these data can be computed in the single number field $K$.

If $\beta^s=\gamma$, write $b=\gcd(s,C)$, $k=s/b$, $\eta=\beta^k$ and $t=ku+v$ with $0\le v<k$. Then

~~~math
   [\mathbb Q(\beta):\mathbb Q(\eta)]=k,\qquad
   Y_t(\beta)=Y_u(\eta)^{k-v}Y_{u+1}(\eta)^v.                 \tag{1}
~~~

In particular $\eta^b=\gamma$ with $b\mid C$. When $s=Ch$, the $C$ roots of $T^C-\gamma$ suffice for every $h$. For each such root $\delta$, $T^h-\delta$ is irreducible over $\mathbb Q(\delta)$ for every $h\ge1$. The exponent $C$ is a sufficient cutoff and can exceed the smallest one.

## Why the remaining exponent gives independent classes

Let $F=K^{\rm ab}$ be the maximal abelian extension of $K$ in a fixed algebraic closure. It contains all roots of unity. If $\gamma$ has an $`l`$th root in $F$, the splitting field of $T^l-\gamma$ over $K$ is abelian. Schinzel's abelian-binomial criterion implies that $\gamma^r$ is an $`l`$th power in $K$, where $r=\gcd(l,w)$. Taking classes modulo torsion gives $l\mid rm$, hence $l\mid C$. [Schinzel, Theorem 2](https://doi.org/10.4064/aa-32-3-245-274)

For the implication used here, choose a primitive $`l`$th root $\zeta$ and a root $\alpha$ of the binomial. An automorphism $\sigma$ of the splitting field sends $\zeta$ to $\zeta^{a_\sigma}$ and $\alpha$ to $\zeta^{b_\sigma}\alpha$. Commutativity gives $(a_\sigma-1)b_\tau=(a_\tau-1)b_\sigma\pmod l$. The gcd of $l$ and all $a_\sigma-1$ equals $r$, by counting the fixed $`l`$th roots of unity. Take an integer linear combination of these exponents and $l$ giving $r$. Applying the same coefficients to the $b_\sigma$ gives an integer $j$ with $r b_\tau=j(a_\tau-1)\pmod l$ for every $\tau$. Thus $\alpha^r\zeta^{-j}\in K$ and its $`l`$th power is $\gamma^r$. It is a unit since $\gamma$ is a unit.

In fact $\gamma$ has a $`C`$th root in $F$. Write $\gamma=\xi u_0^m$ with $\xi\in\mu(K)$ and $u_0\in K$. A $`w`$th root of $u_0$ lies in an abelian extension of $K$ because $K$ contains the $`w`$th roots of unity. Multiplying it by a suitable root of unity gives a $`C`$th root of $\gamma$ in $F$. The possible root indices in $F$ are therefore exactly the divisors of $C$.

Now $F(\beta)/F$ is Galois, and $\sigma\mapsto\sigma(\beta)/\beta$ identifies its group with a subgroup of the $`s`$th roots of unity. If the subgroup has order $e$, then $\beta^e\in F$, so $s/e\mid C$. Conversely all $`b`$th roots of $\gamma$ lie in $F$, including $\eta$. Hence $e\le k$, while $s/e\mid b$ gives $e\ge k$. The $k$ conjugates over $F$ also give $k$ conjugates over $\mathbb Q(\eta)$, proving the degree assertion. In a binary sum, group the positions by exponent modulo $k$. Their coefficients in $1,\beta,\ldots,\beta^{k-1}$ are binary sums at $\eta$. Independence over $\mathbb Q(\eta)$ proves (1), including equality of the labeled partitions.

Write $s_0(x)=\inf_{t\ge1}t^{-1}\log Y_t(x)$, which is the limit by subadditivity. Formula (1) gives $s_0(\beta)=s_0(\eta)$. For $b\mid C$ each $`b`$th root $\eta$ has a $`(C/b)`$th root $\delta$ with $\delta^C=\gamma$. Grouping positions gives $Y_{(C/b)t}(\delta)\le Y_t(\eta)^{C/b}$. Consequently the exact worst rate over the whole radical family is

~~~math
             \inf_{s\ge1,\ \beta^s=\gamma}s_0(\beta)
                   =\min_{\delta^C=\gamma}s_0(\delta).              \tag{2}
~~~

Each term on the right is positive. At an embedding with $|\delta|>1$, choose an integer $j$ with $|\delta|^j\ge2$. Every $`j`$th power is dissociated by geometric summation, giving $s_0(\delta)\ge(\log2)/j$. This supplies a computable positive margin for the entire family without having to evaluate the limiting rates exactly.

For a center primitive modulo roots of unity, even the factor $w$ can be dropped. If $m=1$, the norm of $\beta^s=\gamma$ to $K$ gives $N(\beta)^s=\gamma^{[\mathbb Q(\beta):K]}$. Taking the coordinate of the primitive class in a unit basis shows $s\mid[\mathbb Q(\beta):K]$. Hence the degree is exactly $s$ and every radical has exactly the center's growth rate. The unrestricted problem already admits primitive centers of this kind in any hypothetical sequence of vanishing rates. [Reduction to primitive units](../2026-12-09/counting-slow-multipliers-after-removing-their-rotational-multiplicity.md)

## The identity in a prime field

Let $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$, and let $z\in\mathbb F_p^\times$ have order at least $n$. Suppose a root $y_0^r=z$ with $1\le r\le a$ has a signed collision of width $v_0\le a$. Lift it at one fixed place over $p$ to a nontorsion unit $\theta$ whose minimal polynomial divides the trimmed signed relation. Take $\gamma=\theta^r$, of degree $d<v_0$. The integer $C$ above works simultaneously at every $y^s=z$, $1\le s\le a$, and every width $t\le a$. Specifically (1) holds in the prime field with $y$ and $y^k$ in place of $\beta$ and $\eta$. [Existence and degree of the signed lift](the-exact-binary-count-at-all-but-one-prime-root-of-a-residue.md#lifting-a-collision-at-a-root)

Indeed $p>s$ and reduction of the roots of $T^s-\gamma$ gives all roots of $T^s-z$ in the residue algebraic closure. Choose $\beta$ reducing to $y$. Write $H(x)=\log M(x)=[\mathbb Q(x):\mathbb Q]h(x)$ with $h$ the absolute logarithmic height. Then $\deg\beta\le ds\le a^2$ and $H(\beta)\le H(\gamma)\le rH(\theta)\le(a/2)\log a$, the last step by the signed coefficient two-norm. A nonzero signed difference of width $t\le a$ at $\beta$ has log absolute norm at most $a^2\log a+aH(\beta)<\log p$ for all sufficiently large $p$, uniformly in the inputs. It therefore stays nonzero under reduction. Each class partition also transfers by restricting to that class in the full word. This includes roots at which every binary sum is distinct.

There is a bound on the amount of arithmetic data needed for this product. The $`C`$th root constructed in $K^{\rm ab}$ has height $h(\gamma)/C$. The height bound for an abelian radical over a degree-$`d`$ field therefore gives

~~~math
   C\ll H(\gamma)\frac{(\log(2d))^4}{(\log\log(5d))^2}
       \ll r\,(\log(2v_0))^5 .                                      \tag{3}
~~~

The constants are absolute. In particular when the center $z$ itself has a collision, a single index $C\ll(\log(2v_0))^5$ controls the exact labeled partitions at all its preimages in the stated range, including arbitrary composite indices. [Amoroso and Zannier, Proposition 5.3](https://iris.unito.it/retrieve/5b05af7c-a919-4761-8619-e3353b682320/AbelianoLMS2.pdf#page=13)

## An example with different behavior at odd and even indices

Take $\varphi=(1+\sqrt5)/2$ and $\gamma=\varphi^2$. Here the free unit group is generated by $\varphi$. Indeed a real quadratic unit $1<u<\varphi$ of norm $+1$ would have integral trace strictly between $2$ and $3$, and a unit in the same interval of norm $-1$ would have integral trace strictly between zero and one. The positive units form a discrete cyclic group. Thus $C=4$, and in this example $2$ already suffices.

If $s$ is odd and $\beta^s=\varphi^2$, take the norm to $K$ and project to the free unit group. This gives $s\mid 2[\mathbb Q(\beta):K]$, so the relative degree is $s$. Since $\varphi^2>2$, every class is dissociated and $Y_t(\beta)=2^t$. If $s=2k$ then $\beta^k=\pm\varphi$. The same norm argument gives full degree $k$ over $K$. Alternating the signs of powers translates the support after complementing the corresponding digits, so both signs have the same count. At a multiple of $k$ the answer is

~~~math
                     Y_{ku}(\beta)=(F_{u+3}-1)^k ,
~~~

where $F_0=0,F_1=1$ are the Fibonacci numbers. Formula (1) gives the two adjacent Fibonacci counts at other lengths. The minimum in (2) is $\log\varphi$. [Binary count at the golden ratio](reading-the-large-prime-divisors-of-the-exponent-gcd-from-one-subset-collision.md)

For an exact finite-field check take $p=2^{521}-1$. Taking $\varphi$ as the first root returned by PARI/GP and $z=\varphi^2$ gives the following check at the natural width nine.

~~~gp
p=2^521-1; f=polrootsmod(x^2-x-1,p)[1]; z=f^2;
{
for(s=1,9,
  roots=polrootsmod(x^s-z,p);
  counts=List();
  for(i=1,#roots,
    y=roots[i]; V=[Mod(0,p)]; power=Mod(1,p);
    for(j=1,9, V=Set(concat(V,apply(t->t+power,V))); power*=y);
    listput(counts,#V));
  expected=[512,143,0,240,0,0,512,448,0][s];
  if(Set(Vec(counts))!=if(expected,[expected],[]),error("wrong count")));
}
~~~

At the prime-field width used here the remaining assertion is that some absolute $c>0$ gives $Y_a(x)\ge e^{ca}$ for every $x$ of order at least $n$ at every sufficiently large prime. The modulus and the positive margin in (2) depend on the center, whose degree can grow. [Equivalence for this short binary cube](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

The published finite-field formulation has different quantifiers. Its Theorem 3 asks for some $B>1$ such that at a density-one set of primes, every multiplier of order at least $(\log_2 p)^2$ generates every residue as a sum of at most $(\log_2 p)^B$ terms among its first $\lfloor B\log_2 p\rfloor$ positive powers, with repetitions allowed. The short-cube statement above uses each position at most once. [Published formulation, Theorem 3](https://arxiv.org/pdf/1810.13363#page=2)
