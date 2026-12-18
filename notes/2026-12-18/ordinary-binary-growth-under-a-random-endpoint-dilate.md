# Ordinary binary growth under a random endpoint dilate

For a prime $p$ put $n=\lceil\log_2 p\rceil$, take $x\in\mathbb F_p^\times$ of order at least $n$, and write
~~~math
 S=\left\{\sum_{i=0}^{n-1}\epsilon_i x^i:\epsilon_i\in\{0,1\}\right\},
 \qquad Y=|S|,\qquad g=\frac{\ln Y}{n}.
~~~
On a set of primes of relative natural density one, along any sequence with $g\to0$, every nonempty $D\subseteq\mathbb F_p$ of size at most $Y$ satisfies
~~~math
               |D+uS|\ge |D|Y^{1-o(1)}
                \quad\text{for all but }o(Y)\text{ elements }u\in S.    \tag{1}
~~~
The error is uniform in $D$. The exceptional dilates may depend on $D$. This holds in particular on the order interval $\sqrt p<\mathop{\rm ord}_p(x)\le(p-1)/2$. Both copies of $S$ use the original $n$ positions.

More generally, let $P$ be **any** nonempty subset of $S\times S$. Use projections $\pi_s(a,b)=a+sb$ and $\pi_\infty(a,b)=b$. For any fractional linear bijection $\psi$ of the projective line over $\mathbb F_p$, the direction $s=\psi(U)$ for $U$ uniform on the distinct endpoints in $S$ satisfies
~~~math
              |\pi_s(P)|\ge |P|Y^{-o(1)}
                       \quad\text{with probability }1-o(1).             \tag{2}
~~~
The same holds for $s=\psi(U-V)$ with $U,V$ independent uniform endpoints. The bounds below also treat arbitrary weights, including the law obtained by drawing the bits independently and fairly.

## The finite weighted inequality

For any nonempty set $S\subseteq\mathbb F_p$ define
~~~math
 I=\max_{c,d\in\mathbb F_p,\ t\ne0}
           \#\{(z,w)\in S^2:(z-c)(w-d)=t\}.
~~~
For a finite random variable or vector $Z$ put $q(Z)=\sum_z\Pr(Z=z)^2$. Use the same notation $q(\mu)$ for a probability law $\mu$. Let $W=(A,B)$ have arbitrary law $w(a,b)$ such that in each row $a$, the possible $b$ lie in some affine copy $c_a+d_aS$ with $d_a\ne0$. Assume $\psi(\infty)\ne0$. Define
~~~math
 \begin{aligned}
 r_a&=\left(\sum_b w(a,b)^2\right)^{1/2},\qquad
 F(t)=q(\pi_{\psi(t)}(W))-q(W),
 \\ G&=q(A)-q(W)
   +\mathbf 1_{\psi(\infty)\ne\infty}\big(q(B)-q(W)\big)
   + I\sum_{a\ne a'}r_a r_{a'} .
 \end{aligned}
~~~
Each $F(t)$ is nonnegative. The collision probabilities are computed for fixed $t$, with two independent copies of $W$ and the same direction. Then
~~~math
       \sum_{u\in S}F(u)\le G,                                          \tag{3}
~~~
and
~~~math
       \mathbb E F(U-V)\le G\sqrt{q(\mu)q(\nu)}                          \tag{4}
~~~
for independent $U,V$ with arbitrary laws $\mu,\nu$ on $S$. In particular
~~~math
 \mathbb E F(U)\le G\max_u\mu(u),\qquad
 \Pr(F(U)>T)\le\sqrt{q(\mu)G/T}\qquad(T>0).                              \tag{5}
~~~
The second estimate uses Cauchy–Schwarz on the at most $G/T$ exceptional endpoints. For $W$ supported on $S^2$, every $\psi$ is allowed. If $\psi(\infty)=0$, interchange $A,B$ and use $1/\psi$ in the formulas. This preserves all projection collision probabilities, including at zero and infinity.

### Proof

The excess $F(t)$ counts the mass of ordered pairs of **different** points with equal projection. A finite input giving direction zero contributes $q(A)-q(W)$, and one giving infinity contributes $q(B)-q(W)$. Each occurs at most once in (3). In (4) each such input has probability at most $\sqrt{q(\mu)q(\nu)}$ by Cauchy–Schwarz.

For a nonzero finite direction the remaining pairs require $a\ne a'$ and
~~~math
                       b=b'+\frac{a'-a}{\psi(t)}.                       \tag{6}
~~~
Fix $a,a'$ with $a\ne a'$. For each fixed $b'$ the right side is a non-affine projectivity of $t$, since $\psi$ has its zero at a finite point. After subtracting $c_a$ and dividing by $d_a$, the result has the form $c+h/(t-e)$ with $h\ne0$. For $t=u\in S$ there are at most $I$ pairs $(u,b)$ satisfying (6) in the allowed row, by the definition of $I$. Fixing $b$ and solving instead for $b'$ gives the same bound.

Thus the matrix indexed by $b,b'$ counting admissible $u$ in (6) has row and column sums at most $I$. Any nonnegative matrix $M$ with these bounds satisfies
~~~math
 \sum_{i,j} M_{ij} f_i h_j
   \le\left(\sum_{i,j}M_{ij} f_i^2\right)^{1/2}
       \left(\sum_{i,j}M_{ij} h_j^2\right)^{1/2}
   \le I\|f\|_2\|h\|_2 .
~~~
Use $f_b=w(a,b)$ and $h_{b'}=w(a',b')$ to obtain $I r_a r_{a'}$ for this row pair.

For (4) use the zero-one matrix indexed by $(u,b)$ and $(v,b')$ for (6) with $t=u-v$. Its row and column sums are again at most $I$. Indeed fixing one index leaves an affine substitution $t=u-v$ of the free endpoint variable in a non-affine projectivity. Use $f_{u,b}=\mu(u)w(a,b)$ and $h_{v,b'}=\nu(v)w(a',b')$. The bound becomes $I r_a r_{a'}\sqrt{q(\mu)q(\nu)}$. Summing proves both inequalities.

## Distinct endpoints and fair binary words

If at most $Y$ rows are occupied, then $q(A),q(B)\le Yq(W)$ by Cauchy–Schwarz on each row or column. Also $\sum_{a\ne a'}r_a r_{a'}\le (Y-1)q(W)$. Thus for either direction in (2),
~~~math
                  \mathbb E_s q(\pi_s(W))\le(I+3)q(W).                  \tag{7}
~~~
Take $W$ uniform on $P$, so $q(W)=1/|P|$. Each fixed projection has collision probability at least $1/|\pi_s(P)|$. Markov's inequality bounds the probability of $|\pi_s(P)|\le |P|/L$ by $(I+3)/L$ for every $L>0$. Taking $P=D\times S$ and $\psi$ the identity requires only the row hypothesis, so this also proves the finite version of (1).

For independent $A,B$ with $A$ anywhere in the field and $B$ supported on $S$, take $\psi$ the identity. Now (4) gives
~~~math
 \mathbb E_{U,V} q\big(\pi_{U-V}(W)\big)\le q(A)q(B)
   +\sqrt{q(\mu)q(\nu)}
       \big[q(A)(1-q(B))+I q(B)(1-q(A))\big].                           \tag{8}
~~~
In particular take $A,B,U,V$ each from independent fair binary words on the original powers. Write $q$ for their common single-word collision probability. Then
~~~math
 q^2\le\mathbb E_{U,V} q\big(\pi_{U-V}(W)\big)\le(I+2)q^2 .
~~~
Here the slope is a random signed polynomial with independent digits of probabilities $1/4,1/2,1/4$ at $-1,0,1$. For an ordinary binary slope $U$, (5) gives
~~~math
 \Pr_U\big(q(\pi_U(W))>(1+L)q^2\big)\le\sqrt{(I+1)/L}.                 \tag{9}
~~~
These comparisons use the actual word probabilities. They do not require that distinct endpoints have comparable masses.

## The slow-growth hypothesis and a positive test

The [translated-product bound](../2026-12-16/products-after-arbitrary-translations-of-ordinary-binary-sums.md) supplies a set of primes of relative natural density one on which, simultaneously for all sufficiently large primes and all eligible multipliers with sufficiently small $g$,
~~~math
             \ln(2+I)\ll (\ln Y)\frac{\ln v}{v^{1/5}},
                       \qquad v=\ln(1/g).
~~~
Since $Y\ge n$, taking $L=(I+3)\ln Y$ in (7) proves (1) and (2). The same choice in (8) by Markov's inequality and in (9) shows that, with probability tending to one, either random word direction gives a collision probability between $q^2$ and $q^2Y^{o(1)}$.

Conversely, fix $0<\eta<1$. If for even one $P,\psi$ in (2) the projected size is at most $|P|Y^{-\eta}$ with probability at least $Y^{-\eta/2}$ under either sampling rule, then (7) forces $I+3\ge Y^{\eta/2}$. The same implication holds in (1) with $D\times S$. Hence $Y\ge e^{c_\eta n}$ for some $c_\eta>0$ at all sufficiently large retained primes. By the stronger exceptional-prime quantifier in the translated-product bound, for each fixed $\epsilon>0$ this implication holds outside $O_{\epsilon,\eta}(X^\epsilon)$ primes up to $X$, with a constant $c_{\epsilon,\eta}>0$. The projection bounds alone do not show that any such deficit must occur.
