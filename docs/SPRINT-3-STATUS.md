# Quantum Causality Lab — Sprint 3: certificação de instâncias pequenas

**Versão:** `0.3.0a1` · **Contrato:** `QCL-MATH-001/v0.2.1` · **Estado:** protótipo de certificação exata testado localmente; não foi executado solver numérico.

## 1. Resultado alcançado

Esta sprint implementa e verifica duas famílias de certificados matematicamente **distintas**:

1. **Limite superior** de metade da norma diamante, via testemunha **dual viável** para um SDP de distância de canais, acompanhado por uma testemunha primal que atinge o mesmo valor em uma instância exata.
2. **Inviabilidade** de um SDP PSD sintético, via Farkas: `A*(y)≽0` e `⟨b,y⟩<0`, com `A*(y)` calculado diretamente dos coeficientes, não informado pelo produtor da testemunha.

Os certificados utilizam `fractions.Fraction` e verificação PSD por **todos os menores principais** em matrizes reais simétricas de dimensão até 8. São ferramentas de validação para problemas pequenos: **não são um solver de SDP, não suportam matrizes complexas gerais e não caracterizam QC-CC**.

## 2. SDP exato de distância diamante

Considere os canais qubit `I` e `D` e um parâmetro racional `θ=1/10000`. Defina o canal teste `Cθ=(1−θ)I+θD` e `Δ=J_I−J_Cθ=θ(J_I−J_D)`, em convenção Choi não normalizada `entrada⊗saída`.

O SDP primal para uma diferença de canais CPTP é

\[
\max_{\rho,X}\ \langle \Delta,X\rangle,\qquad
\rho\succeq0,\ \operatorname{Tr}\rho=1,\quad 0\preceq X\preceq\rho\otimes I_2.
\]

Seu valor ótimo é `½||I−Cθ||⋄`. O SDP dual equivalente é

\[
\min_{Y,\mu}\ \mu,\qquad Y\succeq0,\quad Y-\Delta\succeq0,\quad
\mu I_2-\operatorname{Tr}_{out}Y\succeq0.
\]

As testemunhas exatas **escolhidas analiticamente** são:

\[
\rho=I_2/2,\qquad X=J_I/4,\qquad
Y=(3\theta/4)J_I,\qquad \mu=3\theta/4.
\]

O verificador reavalia todas as desigualdades PSD, o traço de `ρ` e ambas as funções objetivo; os valores coincidem exatamente:

\[
\boxed{\tfrac12\|I-C_\theta\|_\diamond=3\theta/4=3/40000.}
\]

Assim, a instância é um **SDP com solução exata conhecida e verificada**, e não a saída de um solver. O backend CVXPY permanece opcional e não foi executado neste ambiente.

## 3. SDP inviável e certificado de Farkas

Outro problema, sobre `X∈S⁺₂` real, requer `X₀₀=0`, `X₁₁=0` e `X₀₁=1`. Escolha a terceira matriz de restrição `A₃=(|0⟩⟨1|+|1⟩⟨0|)/2`, de modo que `⟨A₃,X⟩=X₀₁`.

Para `b=(0,0,1)` e `y=(1,1,-2)`, calcula-se, exatamente,

\[
A^*(y)=\begin{pmatrix}1&-1\\-1&1\end{pmatrix}\succeq0,
\quad \langle b,y\rangle=-2<0.
\]

Isso prova inviabilidade primal sem depender do status de um solver. **Não é um certificado FO, MIX ou QC-CC.**

## 4. Teste de propagação com κ² — exemplo sintético de quatro slots

Para `A1=A2=A` e `B1=B2=B`, estabelecemos uma família artificial de **ordem fixa**:

\[
\mathcal T[A,B]=A\circ B\circ A\circ B,
\qquad \mathcal C_\theta[A,B]=(1-\theta)\mathcal T[A,B]+\theta\mathcal D.
\]

A ordem de uso físico é `B1, A1, B2, A2`. Ambas as famílias admitem implementação com ordem definida e no máximo duas consultas a cada caixa. **O alvo aqui é `T`, não o quantum switch `S`.**

Para cada par de canais CPTP, a diferença é `Δ=θ(J_T−J_D)`. O dual `Y=θJ_T`, `μ=θ` satisfaz exatamente as desigualdades, pois `J_T≽0`, `Y−Δ=θJ_D≽0` e `Tr_out(Y)=θI`. Portanto,

\[
\frac12\|\mathcal T[A,B]-\mathcal C_\theta[A,B]\|_\diamond\le\theta
\]

uniformemente, sem depender de testes amostrais. O verificador também confere **25 pares CPTP racionais** (`I`, `X`, `Z`, `D`, `noisy-X`) e a composição de quatro slots por índices exatos.

Pelo resultado da Sprint 2, para a **mesma base de 35 rotações** e `η,λ<1`, a propagação condicional da cota é:

\[
\epsilon_{univ}(\mathcal C_\theta\text{ versus }\mathcal T)
\le \kappa_\eta\kappa_\lambda\delta
\le 63^2\cdot\frac1{10000}
=\boxed{\frac{3969}{10000}=0{,}3969}.
\]

Esta cota é propositadamente conservadora: o próprio exemplo já possui o limite direto mais forte `≤θ=0,0001`. A finalidade é **testar a passagem do certificado finito para uma afirmação universal**, não produzir avanço sobre QCS-01. Os 25 pares são fixtures adicionais; **não** equivalem à enumeração dos `35×35=1225` pontos icosaédricos. O limite uniforme é demonstrado por álgebra de canais CPTP, não por 25 testes.

A constante aditiva da ramificação depolarizante é compatível com a expansão multilinear no espaço dos canais CPTP, pois as coordenadas de reconstrução de cada família somam 1, consequência da coordenada constante de `J_A^{⊗2}`.

## 5. Estado e bloqueios de cada tarefa

| Tarefa | Estado | Evidência / Limitação |
|---|---|---|
| S3-01 — instância SDP pequena | **CERTIFICADO EXATO ANALÍTICO** | Testemunhas primal/dual sobre canal qubit, sem solver numérico |
| S3-02 — limite superior de erro | **CERTIFICADO EXATO NO TOY** | Dual viável e demonstração uniforme para família FO sintética |
| S3-03 — certificado de inviabilidade | **CERTIFICADO EXATO NO TOY** | Farkas com `A*` recomposto, margem −2; não QC-CC |
| S3-04 — propagação por κ | **DEMONSTRADA CONDICIONALMENTE NO TOY** | `κ₀<63` da Sprint 2 e erro por par certificado; limite 0,3969 |
| S3-05 — baseline MATLAB | **PENDENTE** | MATLAB/Octave indisponível aqui; não executamos `linkFAST.m` nem assimilamos código GPL |
| S3-06 — relatório de evidências | **IMPLEMENTADO** | JSON serializado, teste de corrupção, verificador de entrada e hashes de origem |

**S0-P0-05 (transcrição da Proposição 5), S0-P0-06 (gate computacional), S0-P0-09 (comparação MATLAB/Octave) continuam pendentes.** Não há nenhuma certificação de impossibilidade no QCS-01. Não temos permissão para chamar um status `INFEASIBLE` de prova sem checagem original do cone e de `A*`.

## 6. Reproduzir

```bash
python -m pip install -e '.[dev]'
python -m pytest
python scripts/verify_sprint2_certificate.py
python scripts/run_sprint3.py
python scripts/verify_sprint3_certificate.py
```

- `evidence/sprint3-exact-certificate.json`: entradas e testemunhas completas em racionais.
- `evidence/sprint3-audit.json`: contagens, status, proveniência e referências.
- `evidence/sprint3-pytest.xml`: execução local da suíte.

**Rótulos:** `PROVEN_MATH` para derivação universal condicional; `VERIFIED_EXACT_TOY_SDP` e `VERIFIED_EXACT_TOY_FARKAS` para fixtures; `UNKNOWN` para QCS-01 e correspondência MATLAB; `UNVERIFIED_NUMERIC` para qualquer eventual solução do CVXPY.
