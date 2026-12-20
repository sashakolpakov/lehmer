# Ordinary counts along powers at arbitrary depth

The [growing box of ordinary counts](the-curvature-of-ordinary-subset-counts-on-a-growing-box.md#simultaneous-approximation-on-a-box) can follow powers whose exponents move with the word length. Each direction has its own mesh, determined by the squared length of one projected coordinate. Far enough inside the word the result takes a different form. Polynomially many prescribed translations, each using polynomially many interior powers, change the sampled count by less than every fixed power of the log Mahler measure with high probability.

## The word and its individual meshes

Let $\beta$ run through nontorsion algebraic units of degree $d$, with

~~~math
 H=\ln M(\beta)\to0,\qquad \rho=1-e^{-2H},\qquad
       \frac{d\ln(6n)}n=O_L(\rho^L)\quad\text{for every fixed }L>0 .
~~~

Use $\xi=\beta$, or let $\xi=x$ be a reduction of $\beta$ at any odd $n$-bit prime $p$. With independent fair signs $X_j$, put

~~~math
  N(v)=\#\left\{J\subseteq[0,n)\cap\mathbb Z:
                     \sum_{j\in J}\xi^j=v\right\},\qquad
  Y=\sum_{j=0}^{n-1}\frac{1+X_j}{2}\xi^j .
~~~

Thus $Y$ has law $N(v)/2^n$. Use equality in the field of $\beta$ or in the prime cycle as appropriate. All assertions hold for either reading. Indeed any nonzero difference of two binary sums at $\beta$ has absolute norm at most $n^d e^{nH}<p$ eventually. The finite word partitions agree, and in particular the first $n$ powers remain distinct.

As in [prediction at arbitrary positions](predicting-signs-at-arbitrary-positions-in-a-long-binary-sum.md#statement-and-consequences), project the coordinate vectors in $\ell^2(\mathbb N_0)$ orthogonally onto the real span of real and imaginary parts of the power sequences of the contracting conjugates. Write $u_i$ for their projections,

~~~math
   P_{ij}=\langle u_i,u_j\rangle,\qquad p_i=P_{ii},\qquad
           Z=\sum_{j\ge0}u_jX_j .
~~~

Here $p_0=\rho$, $p_i\le\min(\rho,d/(i+1))$, and $`\sum_j u_j u_j^{\mathsf T}=\mathop{\mathrm{Id}}`$ on this span. The added tail signs from $n$ on are independent of the word. Given their values the reading determines $Z$ by the embeddings.

Take any fixed number $r\ge1$ of distinct positions in $[0,n/2]$, forming a deterministic set $I$ which may vary with the input. Assume for a fixed $B\ge1$ that

~~~math
                     p_i\ge\rho^B\qquad(i\in I).
~~~

There is no condition on the gaps. For $i\in I$ put

~~~math
 \lambda_i=2\sqrt{p_i},\qquad
 De_i=\lambda_i e_i,\qquad We_i=\frac{u_i}{\sqrt{p_i}},\qquad
 K=W^{\mathsf T}W,\qquad G=-W^{\mathsf T}Z ,
~~~

where $e_i$ now denotes a coordinate vector of $\mathbb R^I$. Thus $K_{ii}=1$ and $|K_{ij}|\le1$. Define for $h\in\mathbb Z^I$ and $t\in\mathbb R^I$

~~~math
  t_h=Dh,\quad y_h=Y+\sum_{i\in I}h_i\xi^i,\quad
  f(h)=\frac{N(y_h)}{N(Y)},\qquad
  F(t)=\exp(t^{\mathsf T}G-t^{\mathsf T}Kt/2).
~~~

Write $\Delta_i f(h)=f(h+e_i)-f(h)$ and $\nabla^\alpha=\prod_{i\in I}(\Delta_i/\lambda_i)^{\alpha_i}$ for a multi-index $\alpha$.

## Smooth differences and mixed curvature

**Theorem.** Fix $A>0$ and any fixed multi-index $\alpha$. With probability tending to one every count on the box $`\|t_h\|_\infty\le A`$ is positive, including all points needed in the following differences. For $\Phi(v)=v$ or $\Phi(v)=\ln v$,

~~~math
 \boxed{\displaystyle
   \max_{\|t_h\|_\infty\le A}
       \left|\nabla^\alpha(\Phi\circ f)(h)
          -\partial^\alpha(\Phi\circ F)(t_h+D\alpha/2)\right|
                                  =O_{\Pr}(\rho) .}                    \tag{1}
~~~

Here $O_{\Pr}(\rho)$ denotes a quantity bounded in probability after division by $\rho$. Using $t_h$ in place of the midpoint $t_h+D\alpha/2$ gives error $O_{\Pr}(\sqrt\rho)$. The statement includes order zero. The auxiliary tail in $G$ is unnecessary for assertions involving the counts alone.

In particular, uniformly on the box for $i,j\in I$, including $i=j$,

~~~math
 \boxed{\displaystyle
 \ln\frac{N(y_h+\xi^i+\xi^j)N(y_h)}
             {N(y_h+\xi^i)N(y_h+\xi^j)}
      =-4P_{ij}+O_{\Pr}\big(\rho\sqrt{p_i p_j}\big) .}                \tag{2}
~~~

Indeed the second log derivative of $F$ is $-K_{ij}$, and $\lambda_i\lambda_j K_{ij}=4P_{ij}$. On a single line this gives

~~~math
    \frac{N(y_h-\xi^i)N(y_h+\xi^i)}{N(y_h)^2}
                       =1-4p_i+O_{\Pr}(\rho p_i)
~~~

by shifting the initial point back one step in a slightly larger box and exponentiating.

For each fixed $0<\epsilon<1$ and $L>0$, with probability $1-O_{L,\epsilon}(\rho^L)$ the positivity assertion holds and the absolute errors in (1) and (2) are at most $C_{L,\epsilon}\rho^{1-\epsilon}$ and $C_{L,\epsilon}\rho^{1-\epsilon}\sqrt{p_i p_j}$ respectively. Constants throughout may also depend on the fixed box, orders, $B$ and number of directions. Thus by increasing $L$ one can use these quantitative bounds simultaneously on any prescribed family of at most $\rho^{-B}$ choices of $I$. A set of positions in the last half can be treated by reversing the word and using $\beta^{-1}$, with the meshes and projection of the reversed word. A separate [interior result](#flatness-for-polynomially-many-interior-translations) below allows positions on both sides of the midpoint in one translation.

## One change of sign

At a reading $v$ of positive count let $U_i(v)=\mathbb E[X_i\mid Y=v]$. Changing bit $i$ from zero to one is a bijection giving

~~~math
        N(v)(1-U_i(v))=N(v+\xi^i)(1+U_i(v+\xi^i)).                  \tag{3}
~~~

A product with a zero count means zero. In particular if $|U_i(v)|\le1/2$, the two neighbours $v\pm\xi^i$ have counts at least $N(v)/4$ by using the forward and backward bijections.

Keep the independent tail fixed and write $z(v)$ for the state $Z$ determined by a reading. At any two attainable adjacent readings we have

~~~math
                       z(v+\xi^i)=z(v)+2u_i .
~~~

For a reduction this also follows by lifting the edge. A nonzero difference of two binary readings minus $\beta^i$ has absolute norm at most $(n+1)^d e^{nH}<p$ eventually. Thus along any path of attainable readings from $Y$ to $y_h$ we have $z(y_h)=Z+Wt_h$. The argument allows coincidences among translations.

Let $k=\max(2,|\alpha|)$ and choose an integer $a>1+Bk/2$. We will work on the box of radius $A+2$, taking smooth estimates also on the box of radius $A+3$. Given any fixed $L_0>0$, use the singleton case of [the polynomial predictors (2)](predicting-signs-at-arbitrary-positions-in-a-long-binary-sum.md#statement-and-consequences) at sufficiently high order and moment to obtain $g_i$ for all $i\in I$. Call a reading and its tail good when

~~~math
           |U_i(v)-g_i(z(v))|\le\rho^a\qquad (i\in I).
~~~

The bad probability at the sampled reading is $O(\rho^{L_0})$ by Markov's inequality. At the same time, on the enlarged real box,

~~~math
 \begin{aligned}
     b_i(t)&=g_i(Z+Wt)=l_i(t)+R_i(t),
     \\ l_i(t)&=\langle u_i,Z+Wt\rangle
              =-\tfrac12\lambda_i\big(G_i-(Kt)_i\big),\qquad
     \left\|\|R_i\|_{C^{k+1}}\right\|_{L^q}\ll_q \rho\lambda_i .
 \end{aligned} \tag{4}
~~~

The moment $q$ can be chosen arbitrarily large and fixed before choosing the predictors. This uses the translated form of the predictor theorem, since the columns of $W$ have norm one. Each $G_i$ is a sum of independent signs with squared coefficient sum one by the frame identity. In particular $\Pr(|G_i|>t)\le2e^{-t^2/2}$ by the bound $\cosh x\le e^{x^2/2}$.

## Reaching every point of the box

Fix $0<\epsilon<1$ and $L>0$. For the quantitative version choose the moment in (4) and $L_0$ so large that, except on an event of probability $O(\rho^L)$,

~~~math
   \max_i|G_i|\le C_L\sqrt{\ln(1/\rho)},\qquad
   \max_i\frac{\|R_i\|_{C^{k+1}}}{\lambda_i}\le \rho^{1-\epsilon/3}.
~~~

For example use $q>3(L+1)/\epsilon$ and $L_0>L+Br/2+2$. At each good point reached along a path in the box, the predictors have magnitude at most $C\lambda_i(1+\sqrt{\ln(1/\rho)})$ by (4) and $\rho^a=o(\lambda_i)$. This is below $1/2$ eventually. When both ends are good the absolute log count change on an edge in direction $i$ is at most $C'\lambda_i(1+\sqrt{\ln(1/\rho)})$ by (3).

For each grid point choose a path from zero moving each coordinate monotonically in turn. The sum of the mesh lengths traversed is at most $r(A+2)$. Every count through the first bad point is at least

~~~math
              c_\rho N(Y),\qquad
              c_\rho=\tfrac14\exp(-C''(1+\sqrt{\ln(1/\rho)})).
~~~

Indeed a step out of a good point reaches a positive count and the possible last step to a bad point loses at most the factor four. This also covers a bad starting point.

For a fixed $h$, translating the reading by $\sum_i h_i\xi^i$ is injective and preserves the tail. The probability that the translated point is bad and has count at least $c_\rho N(Y)$ is at most $c_\rho^{-1}O(\rho^{L_0})$, by comparing the two sampling weights. The box has $O(\rho^{-Br/2})$ grid points. A union bound over possible first bad points, using $c_\rho^{-1}=\rho^{-o(1)}$, shows that all points are good and attainable with probability $1-O(\rho^L)$. In particular on this event the state formula holds on the whole grid. For estimates in probability we can now use the untruncated bounds $\max_i|G_i|=O_{\Pr}(1)$ and $`\|R_i\|_{C^{k+1}}=O_{\Pr}(\rho\lambda_i)`$ from (4).

## The error of one step against the smooth model

Write $\psi=\ln F$. By (3), on the good grid

~~~math
 \Delta_i\ln f(h)=L_i(t_h)+O(\rho^a),\qquad
     L_i(t)=\ln(1-b_i(t))-\ln(1+b_i(t+\lambda_i e_i)).
~~~

Uniformly on the real box of radius $A+1$ these logarithms are well-defined with probability tending to one. We claim

~~~math
       L_i(t)=\psi(t+\lambda_i e_i)-\psi(t)
                   +O_{\Pr}(\rho\lambda_i)\qquad\text{in }C^k(t).     \tag{5}
~~~

To see the second-order cancellation, put $b_i^+(t)=b_i(t+\lambda_i e_i)$ and likewise for $l_i^+$. The linear terms in the logarithms give $-l_i-l_i^+$ up to $O_{\Pr}(\rho\lambda_i)$ by (4). The quadratic term is $((b_i^+)^2-b_i^2)/2$. It has $C^k$ norm $O_{\Pr}(\lambda_i^3)$ since $`\|b_i\|_{C^{k+1}}=O_{\Pr}(\lambda_i)`$ and the shift length is $\lambda_i$. The Taylor remainders have the same bound, by the smooth Taylor formula on $[-1/2,1/2]$. Now $\lambda_i^2\le4\rho$ and

~~~math
       -l_i(t)-l_i^+(t)
          =\lambda_i(G_i-(Kt)_i)-\lambda_i^2/2
          =\psi(t+\lambda_i e_i)-\psi(t).
~~~

This proves (5). On the quantitative event above the same proof gives a $C^k$ error bounded by $O(\lambda_i\rho^{1-\epsilon/3})$, since each fixed power of $1+\sqrt{\ln(1/\rho)}$ is $\rho^{-o(1)}$.

Let $E(h)=\ln f(h)-\psi(t_h)$. Since $E(0)=0$, summing (5) along the same paths costs $O_{\Pr}(\rho)$ plus $O(\rho^{a-B/2})$ from the unsmoothed grid errors. For any nonzero multi-index $\gamma$ of order at most $k$, use (5) in a direction $i$ with $\gamma_i>0$. Each remaining normalized difference on the smooth error is an average of a derivative in its direction. On the raw grid error the total cost, including division by $\lambda_i$, is at most

~~~math
                       O_k(\rho^a\prod_j\lambda_j^{-\gamma_j})
                             =O_k(\rho^{a-B|\gamma|/2}).
~~~

Our choice of $a$ makes this $o(\rho)$. Hence on the box of radius $A$,

~~~math
            \max_{|\gamma|\le k}\ \max_h |\nabla^\gamma E(h)|
                                      =O_{\Pr}(\rho).                 \tag{6}
~~~

The bound holds also on radius $A+1/2$ eventually, since the finitely many additional grid shifts have size $O_k(\sqrt\rho)$. On the quantitative event the right side is $O(\rho^{1-\epsilon/3})$.

## From logarithms to counts and derivatives

The same estimate as (6) holds for $e^E-1$. Indeed in the power series each normalized difference of $E^j$ is a sum of at most $j^k$ products of $j$ shifted normalized differences of $E$, including order zero. This follows by the discrete product rule

~~~math
 \Delta_i(ab)(h)=a(h+e_i)\Delta_i b(h)+b(h)\Delta_i a(h).
~~~

If the maximum in (6) on the enlarged box is $b\le1$, the series is bounded by $\sum_{j\ge1}j^k b^j/j!\ll_k b$. The smooth function $F$ has bounded $C^{k+2}$ norm in probability on this box, and on the quantitative event the norm is at most $\rho^{-o(1)}$ by the bound on $G$. Apply the product rule to $f(h)-F(t_h)=F(t_h)(e^{E(h)}-1)$ to obtain the same $O_{\Pr}(\rho)$ bound for all normalized differences of the count error, or $O(\rho^{1-\epsilon})$ on the quantitative event.

It remains to compare the normalized differences of the smooth model itself with derivatives. For $\Psi=\psi$ or $\Psi=F$, repeated integration gives the normalized difference of $\Psi(t_h)$ of order $\alpha$ as the average of $\partial^\alpha\Psi(t_h+V)$, where $V$ is the sum of independent uniform displacements. There are $\alpha_i$ displacements uniform on $[0,\lambda_i]$ in direction $i$. The mean displacement is $D\alpha/2$ and the mean squared fluctuation about it is at most $|\alpha|\rho/3$. Taylor expansion at the mean proves (1), including its quantitative version. At the initial point the first derivative bound alone costs $O_{\Pr}(\sqrt\rho)$.

## Fixing a bounded number of signs

The mesh theorem also gives the suffix version of the growing box. More generally, fix any bounded number of signs at prescribed sites $J\subseteq[0,n/2]$ to values $`\sigma_j\in\{-1,1\}`$. Sample and count only the words meeting the prescription. The set $J$ may meet $I$. In (1) use

~~~math
            G_*=-W^{\mathsf T}\left(Z-\sum_{j\in J}\sigma_j u_j\right).
~~~

Then (1)–(2) hold with the same orders of error. Taking only the first sign negative counts the words on $\xi,\ldots,\xi^{n-1}$.

Here are the details. At a full reading $v$ the fraction of words satisfying the prescription is

~~~math
   \pi(v)=2^{-|J|}\left(1+
       \sum_{\varnothing\ne S\subseteq J}
          \left(\prod_{j\in S}\sigma_j\right) U_S(v)\right),\qquad
   U_S(v)=\mathbb E\left[\prod_{j\in S}X_j\ \middle|\ Y=v\right].
~~~

Add the finitely many predictor tests $|U_S(v)-g_S(z(v))|\le\rho^a$ to the definition of good, using [the joint prediction theorem (2)](predicting-signs-at-arbitrary-positions-in-a-long-binary-sum.md#statement-and-consequences) at the same accuracies. The bad probability and the path argument hold unchanged. Before conditioning, in $C^{k+1}$ on the enlarged box,

~~~math
 g_S(Z+Wt)=
 \begin{cases}
   \langle u_j,Z+Wt\rangle+O_{\Pr}(\rho^{3/2}) & S=\{j\},
   \\ O_{\Pr}(\rho^{|S|/2}) & |S|\ge2 .
 \end{cases}
~~~

Indeed in each mixed Hermite term a linear reading contributes $O_{\Pr}(\sqrt\rho)$ including its derivatives and a paired contraction contributes at most $\rho$. The normalized linear readings have the same sign tail bound as the coordinates of $G$. The predictor remainder has every required fixed moment at its stated scale by choosing the moment in the theorem sufficiently high. Consequently the displayed errors also hold with a factor $\rho^{-\epsilon/3}$ outside a set of probability $O(\rho^L)$.

In the ratio of the prescribed counts the additional factor is $\pi(y_h)/\pi(Y)$. The smooth approximant to $2^{|J|}\pi$ is uniformly close to one. Taking the logarithm and subtracting its value at zero therefore gives on the grid

~~~math
       \ln\frac{\pi(y_h)}{\pi(Y)}
          =\sum_{j\in J}\sigma_j\langle u_j,Wt_h\rangle
                 +R(t_h)+O(\rho^a),
          \qquad \|R\|_{C^k}=O_{\Pr}(\rho).
~~~

The quantitative error for $R$ is $O(\rho^{1-\epsilon/3})$ by the same estimates. This changes the linear coefficient from $G$ to $`G_*`$ and satisfies (6) for the remaining error by the bound on $a$. All estimates persist after conditioning, since the prescription has probability $2^{-|J|}$. The proof for the counts now applies unchanged.

## Flatness for polynomially many interior translations

Return to the full word. Fix $0<\eta<1/2$ and $B>0$. Specify in advance at most $\rho^{-B}$ translations $s$, each a sum of at most $\rho^{-B}$ terms of the form $\pm\xi^i$ with

~~~math
                           \eta n\le i\le(1-\eta)n .
~~~

Repetitions are allowed. These choices may depend on the input. For every fixed $L>0$,

~~~math
    \boxed{\displaystyle
       \mathbb E\max_s\left|\frac{N(Y+s)}{N(Y)}-1\right|
                                  \ll_{L,B,\eta}\rho^L .}             \tag{7}
~~~

In particular for any fixed $a,L>0$ all requested counts are positive and all relative errors are at most $\rho^a$ with probability $1-O_{a,L,B,\eta}(\rho^L)$, by using (7) at order $a+L$. This also gives log count errors at most $2\rho^a$ on the same event.

For the proof write $\mu$ for the full law and $\nu_i$ for the law after omitting site $i$. Write $\tau_v$ for translation by $v$. Then

~~~math
    \mu=\tfrac12(\nu_i+\tau_{\xi^i}\nu_i),\qquad
    \|\mu-\tau_{\xi^i}\mu\|_{\rm TV}
       \le\|\nu_i-\tau_{\xi^i}\nu_i\|_{\rm TV}
       =\mathbb E|U_i(Y)|.
~~~

The inequality is contraction under independent addition and the last identity follows from the two equally likely values of the omitted bit. In the first half, [the singleton estimate (3)](predicting-signs-at-arbitrary-positions-in-a-long-binary-sum.md#statement-and-consequences) gives

~~~math
       \mathbb E|U_i(Y)|\ll_C \sqrt{p_i}+\rho^C
                      \le \sqrt{d/(\eta n)}+\rho^C
~~~

for arbitrarily large fixed $C$. In the last half multiply the reading by $\xi^{1-n}$ and reverse the bits. The new index $n-1-i$ has $n-i\ge\eta n$, so the same bound follows for the inverse unit. The width assumption makes both bounds $O_C(\rho^C)$ uniformly over all these positions.

By the triangle inequality in total variation the cost for any signed sum is at most the sum of the individual costs. For any deterministic offset $v$,

~~~math
   \mathbb E\left|\frac{N(Y+v+s)-N(Y+v)}{N(Y)}\right|
       \le \sum_y |\mu(y+s)-\mu(y)|
       =2\|\mu-\tau_s\mu\|_{\rm TV}.
~~~

Here summing only over the support of $Y$ can only reduce the sum after translating by $v$. Set $v=0$, sum over the requests, and take $C>L+2B$ to get (7).

One may also take all offsets $v=\sum_{i\in I}h_i\xi^i$ in the enlarged mesh box simultaneously. There are polynomially many and one can increase $C$ to cover them. Consequently (1)–(2) for the full word hold simultaneously with $N(y_h)$ replaced by $N(y_h+s)$ for each prescribed interior translation and the original denominator $N(Y)$ retained. Indeed for any fixed $a,L>0$ all additive errors for the normalized counts are at most $\rho^a$ with probability $1-O(\rho^L)$. The lower bound $c_\rho=\rho^{o(1)}$ on all the original normalized counts on the quantitative event permits taking logarithms, and each fixed normalized difference loses at most a fixed power of $\rho$.
