# Quantum Causality Lab — Especificações v0.2.1

**Data:** 18 de novembro de 2026  
**Estado:** revisão documental completa; implementação e verificação computacional ainda não iniciadas.  
**Origem:** 10 rodadas do terceiro debate + parecer crítico DeepSeek sobre a v0.1 + revisão independente de convenções e recursos.

## Índice do pacote

| Arquivo | Finalidade |
|---|---|
| [01-SCIENTIFIC-SPEC.md](01-SCIENTIFIC-SPEC.md) | QCS-01, hipóteses, canais, base 35, limites, FO/MIX/QC-CC, certificação |
| [02-ENGINEERING-SPEC.md](02-ENGINEERING-SPEC.md) | Arquitetura, dados, solvers, capacidade, testes e execução |
| [03-VISUALIZATION-SPEC.md](03-VISUALIZATION-SPEC.md) | Esfera de Bloch, quantum switch, grupo A5, visualização 3D, dados e estados de evidência |
| [05-QC-CC-FORMULATION.md](05-QC-CC-FORMULATION.md) | Formulação por históricos, equações de contrato, dual por bloco e bloqueios de transcrição da Proposição 5 |
| [MATHEMATICAL-CONVENTIONS.md](MATHEMATICAL-CONVENTIONS.md) | **Contrato matemático**: Choi, link product, índices, slots, dual, limites de erro e dimensionamento |
| [04-SPRINT-0-CHECKLIST.md](04-SPRINT-0-CHECKLIST.md) | **Portões de prontidão**; critérios de aceite, evidências P0 e prioridades P1 |
| [CHANGELOG.md](CHANGELOG.md) | Histórico v0.1 → v0.2 → v0.2.1, riscos e correções de feedback |

## O que mudou na v0.2 (preservado na v0.2.1)

1. **Link product:** convenção de entrada-primeiro, Choi não normalizada, composição por índices e transposição parcial fixadas matematicamente; comparação integral com o baseline **continua sendo um teste da Sprint 0**.
2. **Repetição de canais:** slots independentes são multilineares; identificar A1=A2 torna a saída geralmente quadrática em A, então o teste equivocado de linearidade em A foi substituído.
3. **Dimensões:** 8 fatores qubit → Hilbert 256 → matriz 256×256; com controle+alvo externos (in/out), 12 fatores → Hilbert 4096 → matriz 4096×4096 (densas, sem reduções). Não confundir dimensões de Hilbert com número de entradas.
4. **Família infinita:** 35×35 garante completude para **igualdade exata**. Para aproximação, exige \(\kappa_\eta\kappa_\lambda\) e uma cota rigorosa sobre os fatores de amplificação.
5. **Condicionamento:** procedimento por resíduos, escalonamento por setores, bases alternativas e precisão elevada; sem limiar arbitrário 1e6.
6. **Certificados:** matriz primal/dual por classe, direção lógica FO/MIX/QC-CC, provas independentes e projeção setorial apenas exploratória.
7. **Solvers:** Clarabel acrescentado a SCS/MOSEK como candidato; decisão condicionada a benchmark.
8. **Interface:** grafo de geradores do grupo A5 e faixa \([0,u(\eta,\lambda)]\) para regiões sem limite inferior certificado.

## Status do conhecimento

**Provado como matemática do modelo (não como resultado numérico executado):** \(\dim\mathcal V_\eta^{(2)}=35\) para \(\eta<1\); completude de um conjunto de 60 rotações do grupo icosaédrico; existência de subconjunto-base com 35; cota superior da distância de simulação nos parâmetros; fronteiras de erro ótimo nulo em hipóteses explicitadas.

**Em aberto:** se uma estratégia QC-CC(2,2) simula exatamente, para todos \(U,V\in U(2)\), a família com \(\eta=\lambda=1/2\). A viabilidade computacional da implementação com controle e alvo preservados também está aberta até benchmark.

**Não reivindicamos:** originalidade da representação 35/icosaedro sem revisão comparativa; prova de emergência do tempo; prova de impossibilidade baseada em `INFEASIBLE` bruto.

## Status dos portões

Os **documentos** v0.2.1 estão atualizados. O documento QC-CC de históricos define o contrato, mas **não** substitui a transcrição da Proposição 5 nem os testes P0 antes de implementar o SDP completo. Os itens de **execução/verificação da Sprint 0** continuam pendentes. Não interpretar esta atualização de especificação como validação do código, do SDP ou dos resultados.

## Referências verificadas para metodologia

- [Bavaresco et al. (2025)](https://www.nature.com/articles/s41467-025-64996-6)
- [Wechs et al. (2021)](https://doi.org/10.1103/PRXQuantum.2.030335) e [erratum QC-QC (2023)](https://doi.org/10.1103/PRXQuantum.4.030901)
- [Repositório MATLAB/YALMIP de Bavaresco/Quintino](https://github.com/mtcq/switch_simulation), GPL-3.0; seus exemplos não equivalem automaticamente ao nosso QCS-01.
- [Clarabel SDP](https://clarabel.org/stable/user_guide_chordal/)

## Parecer DeepSeek v0.2 — decisões incorporadas na v0.2.1

- **Sprint 0:** antecipar a enumeração do grupo icosaédrico (60 elementos) e a verificação de posto 35, deixando a **seleção final/hash** para Sprint 2.
- **Sprint 0 → SDP:** novo [05-QC-CC-FORMULATION.md](05-QC-CC-FORMULATION.md), ainda com transcrição/fixtures bloqueantes, antes de codificar QC-CC.
- **Reprodutibilidade:** seleção final ordenada e SHA-256 como requisito para resultados certificados, não hash inventado nesta versão.
- **Aproximação:** prova adicional de que, para índices de base fixos e \(\eta<1\), as coordenadas exatas e \(\kappa_\eta\) não dependem de \(\eta\); o condicionamento **numérico** ainda pode piorar.
- **Visualização:** V2 isolada após Sprint 1; primeira entrega conjunta V2+V3 após Sprint 2.

Nenhum código ou certificado científico foi validado com a publicação desta atualização documental.
