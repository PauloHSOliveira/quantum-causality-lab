# Quantum Causality Lab — Visualization & Interaction Specification

**ID:** QCL-VIS-001  
**Versão:** 0.2.1 — proposta de experiência, não implementação  
**Data:** 18/11/2026  
**Dependências:** [especificação científica](01-SCIENTIFIC-SPEC.md), [engenharia](02-ENGINEERING-SPEC.md), [convenções matemáticas](MATHEMATICAL-CONVENTIONS.md)

## 1. Princípio

**Visualizar não é demonstrar.** Toda cena deve declarar se representa (a) uma grandeza física definida no modelo, (b) uma construção matemática abstrata ou (c) uma metáfora didática. Não desenhar geometrias quânticas não calculadas como se fossem fatos empíricos.

O laboratório deve permanecer funcional mesmo sem WebGL: tabelas, diagramas 2D, equações e relatórios devem permitir inspecionar o mesmo resultado.

## 2. Taxonomia visual e evidência

### Origem de cada elemento

- `MODEL_EXACT`: geometria ou valor calculado de equação validada; ex.: transformação da esfera de Bloch.
- `PROVEN_MATH`: resultado com demonstração analítica; ex.: posto 35.
- `VERIFIED_CERT`: otimização com certificado independentemente verificado.
- `NUMERICAL_ESTIMATE`: resultado de solver ou amostragem não certificado.
- `UNKNOWN`: região matematicamente não resolvida.
- `PEDAGOGICAL_METAPHOR`: animação para explicar, sem identidade com realidade física literal.

**Regra de UX:** a legenda de evidência fica sempre visível no painel de detalhes e no relatório exportado. Não usar cores sozinhas para comunicar o status.

## 3. Experiências

### V1 — Quantum Switch Explorer

**Pergunta:** o que distingue ordem fixa, mistura clássica e controle coerente?

**Visual:** duas operações nomeadas A/B conectadas por trajetórias abstratas; controle quântico em estado \(|0\rangle,|1\rangle,|+\rangle\); resultados e interferência derivados do núcleo matemático.

**Controles:** escolha de canais, preparação de controle/alvo, comparar FO/MIX/switch, visualizar representação de Kraus e Choi, traçar probabilidades de medições selecionadas.

**Importante:** não desenhar caminhos como trajetórias literais de partículas no espaço-tempo. Rótulo fixo: `Representação operacional, não geometria fundamental`.

**Aceite:** para casos conhecidos, saídas coincidem numericamente com o núcleo de referência; mudança de representação de Kraus não modifica a cena física final.

### V2 — Esfera de Bloch 3D

**Pergunta:** como \(U\) e \(\eta\) afetam um estado de qubit?

**Visual:** esfera unitária, vetor inicial e final, eixo de rotação, canal ruidoso como transformação \(\mathbf r\mapsto(1-\eta)R(U)\mathbf r\).

**Controles:** eixo/ângulo do unitário, \(\eta\in[0,1]\), escolha do estado inicial, comparação de dois canais.

**Aceite:** comprimento do vetor final exatamente proporcional a \(1-\eta\) para estados com mesmo raio inicial, dentro da tolerância declarada; \(\eta=1\) retorna centro da esfera para qualquer entrada.

### V3 — Icosahedral Basis Lab — **primeiro marco 3D**

**Pergunta:** como 60 rotações do icosaedro geram um espaço linear de dimensão 35 para duas consultas?

**Visual:** icosaedro orientável, 60 elementos do grupo de rotações, subconjunto de 35 selecionadas, matriz de avaliação e decomposição 1+9+25. Adicionar **grafo de geradores** e tabela de composição/grupo quando útil; não exigir que o usuário diferencie visualmente 60 orientações superpostas. Não tentar desenhar 35 dimensões como coordenadas espaciais reais.

**Controles:** selecionar rotação \(g\), reproduzir transformação no icosaedro e na esfera de Bloch, alternar base completa/reduzida, parâmetro \(\eta\), inspecionar produto de elementos, inverso, ordem e classe de conjugação, ver estrutura da prova de posto.

**Painéis vinculados:**

- Elemento \(g\in A_5\), matriz \(R_g\), classe de conjugação/ordem quando disponível.
- \(J_{\eta,U_g}\) e representação de Pauli.
- `rank=35` como resultado demonstrado, com link para certificado algébrico exato.
- Número de condição da representação numérica como estimativa medida, separado do posto exato.

**Aceite:** seleção de base destaca exatamente 35 rotações; as outras 25 não são apresentadas como “fisicamente redundantes”, mas como linearmente dependentes **para a tarefa especificada de duas consultas**.

### V4 — Setores de SO(3)

**Pergunta:** o que significa \(35=1+9+25\)?

**Visual:** decomposição interativa em três setores de harmônicos/coeficientes matriciais, com rótulos \(\ell=0,1,2\). Renderização 3D é opcional; um diagrama matricial 2D pode ser matematicamente mais honesto.

**Controles:** selecionar setor, exibir suas componentes, verificar ortogonalidade sob o grupo icosaédrico e contribuição às coordenadas da família.

**Aceite:** nunca implicar que spin \(\ell=2\) é uma obstrução causal comprovada. Uma eventual decomposição de testemunha deve ser rotulada como análise exploratória; **projeção setorial de uma testemunha válida não é automaticamente um certificado**. Só aceitar como prova se a componente projetada satisfizer novamente as restrições do cone dual.

### V5 — Simulation Comparison

**Pergunta:** que classe de circuitos consegue simular quais instâncias?

**Visual:** diagramas de quatro slots para AABB, ABAB, ABBA, BAAB, BABA e BBAA; camadas FO/MIX/QC-CC como distinções operacionais; status de experimento por classe.

**Controles:** orçamento, classe, entradas, caso de referência, detalhes das condições de causalidade.

**Aceite:** uma falha de ABAB não aparece como falha de MIX ou QC-CC; resultados por classe têm escopos independentes.

### V6 — Optimization & Certificate Explorer

**Pergunta:** por que determinado resultado pode ou não ser considerado prova?

**Visual:** configuração da otimização, matriz de restrições como mapa de estrutura, resíduos primal/dual, margem certificada, histórico de verificação e arquivos.

**Controles:** abrir instância, comparar solver/certificador, ver números exatos/intervalares, alternar prosa/diagnóstico.

**Aceite:** `INFEASIBLE` sem certificado aparece como `Resultado numérico não verificado`; uma prova exige verificação apropriada do cone dual e margem controlada, não apenas um operador PSD isolado.

### V7 — Noise Error Landscape — **após dados suficientes**

**Pergunta:** como o erro ótimo e seus limites dependem de \((\eta,\lambda)\)?

**Visual:** eixos \(\eta\), \(\lambda\) e erro; quatro bordas com erro zero; **superfície da cota superior** \(u(\eta,\lambda)\) demonstrada; **volume/faixa vertical admissível** \([0,u(\eta,\lambda)]\) quando não houver cota inferior certificada; pontos com limites inferiores certificados; regiões não resolvidas visualmente distintas. Não representar a superfície superior como \(\epsilon_{2,2}\) ótimo.

**Controles:** filtrar classe de estratégias, alternar cota superior/valores de estratégia/certificados, inspecionar proveniência, comparar pontos.

**Aceite:** nenhuma superfície lisa que pretenda representar \(\epsilon_{2,2}\) é inventada entre pontos desconhecidos. Sem cota inferior válida, mostrar a faixa sombreada \([0,u]\) com legenda explícita `erro ótimo desconhecido dentro desta faixa`; usar status `UNKNOWN`, nunca `VERIFIED_CERT`.

### V8 — Causal Refinement Atlas — **exploratório e posterior**

**Pergunta:** o que significa refinar operações em subeventos num modelo com ordem parcial definida?

**Visual:** grafos de eventos, interfaces entrada/saída, relações de influência e colapso visual de subeventos em laboratórios abstratos.

**Aceite:** cada grafo é rotulado como modelo matemático específico; não sugere observação de uma geometria física fundamental nem prova que refinamentos físicos arbitrários exigem determinado número de eventos.

## 4. Jornada inicial

1. **Início:** escolher “Aprender” ou “Investigar”.
2. **Aprender:** V1/V2, casos de referência, equações contextualizadas.
3. **Investigar:** selecionar QCS-01; ver parâmetros, orçamentos, resultados e dados.
4. **Explorar simetrias:** V3/V4 com base icosaédrica e certificado de posto.
5. **Simular:** executar caso pequeno ou abrir experimento pré-calculado.
6. **Inspecionar evidência:** V6; exportar manifesto, relatório e artefatos.

**Sequência de entrega visual:** após Sprint 1 pode existir um protótipo independente de **V2 (Bloch)**, sem prometer V3. **V3 (base icosaédrica)** requer a seleção certificada de 35 elementos e os artefatos finais da Sprint 2. Portanto, a **primeira entrega visual conjunta V2+V3** ocorrerá **após a Sprint 2**, mesmo que V2 isolada esteja disponível antes. Essa entrega não requer SDP QC-CC.

## 5. Design e comportamento

- Layout de pesquisa: viewport 3D principal + painel compacto de parâmetros + painel de equações/resultados + barra de proveniência.
- Preferir câmera orbital controlada, zoom moderado, grade desligável, orientação eixos rotulados quando significativos.
- Estados `loading`, `unknown`, `solver-only`, `verified`, `error` diferenciados por texto e ícones, não somente cores.
- Permitir pausar animações; respeitar `prefers-reduced-motion`; navegação por teclado para controles e painel de seleção.
- Renderizar fórmulas em LaTeX; exibir convenções num popover/inspector.
- Resultados de solver podem surgir por streaming de progresso, mas nenhuma evidência é promovida automaticamente ao estado “certificada”.
- Sempre fornecer alternativa 2D/tabular dos resultados matemáticos.

## 6. Contrato de ligação visual com ciência

Cada elemento visual de dado deve apontar para um identificador de variável do núcleo e, para resultados, um artefato versionado.

Exemplo conceitual:

```json
{
  "scene": "icosahedral-basis",
  "element_id": "rotation-g17",
  "mathematical_object": "A5.rotation[17]",
  "display_properties": ["rotation_matrix", "choi", "basis_membership"],
  "evidence_level": "PROVEN_MATH",
  "artifact_ref": "basis-35-proof-v1"
}
```

Propriedades de câmera, luz e material não recebem significado científico por padrão. As posições tridimensionais em diagramas de circuitos são coordenadas de layout, não coordenadas espaço-temporais.

## 7. Testes visuais e aceitação

| ID | Teste |
|---|---|
| VIS-01 | Estado inicial com \(\eta=0\) mostra rotação na superfície da esfera de Bloch |
| VIS-02 | Estado com \(\eta=1\) mostra vetor final no centro |
| VIS-03 | V3 mostra 60 rotações, das quais 35 são membros da base certificada |
| VIS-04 | Elementos 3D e painel numérico consultam o mesmo objeto matemático |
| VIS-05 | Tela de erro não interpola região desconhecida como resultado ótimo |
| VIS-06 | Inviabilidade em FO não muda status de MIX ou QC-CC |
| VIS-07 | Um solver sem certificado nunca recebe rótulo visual de prova |
| VIS-08 | Alternativa 2D contém todas as informações essenciais da cena |
| VIS-09 | Snapshot e teste de interação se mantêm consistentes nas versões suportadas |
| VIS-10 | V3 permite navegar no grafo de geradores/tabela do grupo e vincula cada elemento à mesma matriz de rotação |
| VIS-11 | V7 não apresenta somente cota superior como valor ótimo; exibe faixa admissível e origem da prova |
| VIS-12 | Projeção em setores de uma testemunha não recebe automaticamente nível de evidência `VERIFIED_CERT` |

## 8. O que fica fora do primeiro release

- Modelagem de gravidade quântica ou espaço-tempo curvo emergente.
- Cones de luz reais inferidos de matrizes de Choi sem um modelo geométrico adicional.
- Animações que atribuam trajetória temporal objetiva a processos com ordem operacional indefinida.
- Streaming de cálculo SDP pesado dentro do canvas 3D.
- Interpretação automática de testemunhas por setor como explicação causal comprovada.

## 9. Dependências entre as cenas

```mermaid
flowchart LR
  M0[Núcleo de canais] --> V1[Quantum Switch]
  M0 --> V2[Esfera de Bloch]
  M1[Grupo A5 + base exata] --> V3[Icosaedro]
  M1 --> V4[Setores SO3]
  M2[FO/MIX/QC-CC] --> V5[Comparador]
  M3[Certificações] --> V6[Explorador]
  M2 --> V7[Landscape de erro]
  M3 --> V7
  R[Modelo causal formal adicional] --> V8[Refinamento causal]
```

**Prioridade:** V2 e V3 após M0/M1; V1 em paralelo como material didático ligado a resultados validados; V5/V6 depois dos primeiros problemas de otimização; V7 apenas com dados suficientes; V8 como extensão de pesquisa separada.
