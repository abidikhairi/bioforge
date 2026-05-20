defmodule BioForge.SequenceSimilarity.NeedlmanWunsch do
  @moduledoc """
  Global sequence alignment using the Needleman-Wunsch algorithm.

  Aligns two sequences end-to-end by filling a dynamic programming
  matrix and tracing back the optimal path.
  """

  @type sequence :: String.t()
  @type score    :: integer()
  @type cell     :: {score(), :diag | :up | :left | :none}
  @type matrix   :: %{{non_neg_integer(), non_neg_integer()} => cell()}


  @doc """
  Align two sequences and return the alignment result.

  ## Parameters
    - seq_a      : first sequence string
    - seq_b      : second sequence string
    - match      : score for a matching pair      (default  1)
    - mismatch   : penalty for a mismatch         (default -1)
    - gap        : penalty for a gap              (default -2)

  ## Returns
    A map with keys :aligned_a, :aligned_b, :score, :identity,
    :matches, :mismatches, :gaps.
  """
  @spec align(sequence(), sequence(), score(), score(), score()) :: map()
  def align(seq_a, seq_b, match \\ 1, mismatch \\ -1, gap \\ -2) do
    a = String.upcase(seq_a) |> String.graphemes()
    b = String.upcase(seq_b) |> String.graphemes()
    m = length(a)
    n = length(b)

    matrix = build_matrix(a, b, m, n, match, mismatch, gap)

    {aligned_a, aligned_b} = traceback(matrix, a, b, m, n)

    stats = compute_stats(aligned_a, aligned_b)

    Map.merge(stats, %{
      aligned_a: Enum.join(aligned_a),
      aligned_b: Enum.join(aligned_b),
      score:     elem(matrix[{m, n}], 0)
    })
  end

  # ── Phase 1 + 2: build the full DP matrix ───────────────────────────────────

  defp build_matrix(a, b, m, n, match, mismatch, gap) do
    matrix =
      for i <- 0..m, j <- 0..n, into: %{} do
        cond do
          i == 0 and j == 0 -> {{0, 0}, {0, :none}}
          i == 0             -> {{0, j}, {j * gap, :left}}
          j == 0             -> {{i, 0}, {i * gap, :up}}
          true               -> {{i, j}, {0, :none}}
        end
      end

    Enum.reduce(1..m, matrix, fn i, acc ->
      Enum.reduce(1..n, acc, fn j, acc2 ->
        ai = Enum.at(a, i - 1)
        bj = Enum.at(b, j - 1)
        sub = if ai == bj, do: match, else: mismatch

        {score_diag, _} = acc2[{i - 1, j - 1}]
        {score_up,   _} = acc2[{i - 1, j}]
        {score_left, _} = acc2[{i, j - 1}]

        diag = score_diag + sub
        up   = score_up   + gap
        left = score_left + gap

        {best_score, best_dir} =
          [{diag, :diag}, {up, :up}, {left, :left}]
          |> Enum.max_by(fn {s, _} -> s end)

        Map.put(acc2, {i, j}, {best_score, best_dir})
      end)
    end)
  end

  # ── Phase 3: traceback from (m, n) → (0, 0) ────────────────────────────────

  defp traceback(matrix, a, b, m, n) do
    do_traceback(matrix, a, b, m, n, [], [])
  end

  defp do_traceback(_matrix, _a, _b, 0, 0, acc_a, acc_b),
    do: {acc_a, acc_b}

  defp do_traceback(matrix, a, b, i, j, acc_a, acc_b) do
    {_, dir} = matrix[{i, j}]

    case dir do
      :diag ->
        do_traceback(matrix, a, b, i - 1, j - 1,
          [Enum.at(a, i - 1) | acc_a],
          [Enum.at(b, j - 1) | acc_b])

      :up ->
        do_traceback(matrix, a, b, i - 1, j,
          [Enum.at(a, i - 1) | acc_a],
          ["-" | acc_b])

      :left ->
        do_traceback(matrix, a, b, i, j - 1,
          ["-" | acc_a],
          [Enum.at(b, j - 1) | acc_b])
    end
  end

  # ── Statistics ───────────────────────────────────────────────────────────────

  defp compute_stats(aligned_a, aligned_b) do
    pairs = Enum.zip(aligned_a, aligned_b)
    total = length(pairs)

    {matches, mismatches, gaps} =
      Enum.reduce(pairs, {0, 0, 0}, fn
        {"-", _}, {m, mm, g} -> {m, mm, g + 1}
        {_, "-"}, {m, mm, g} -> {m, mm, g + 1}
        {x, x},  {m, mm, g} -> {m + 1, mm, g}
        _,                   {m, mm, g} -> {m, mm + 1, g}
      end)

    identity =
      if total > 0,
        do: Float.round(matches / total * 100, 1),
        else: 0.0

    %{matches: matches, mismatches: mismatches, gaps: gaps, identity: identity}
  end

  # ── Pretty printer ───────────────────────────────────────────────────────────

  @doc "Print a human-readable alignment to stdout."
  def print_result(result) do
    mid =
      Enum.zip(String.graphemes(result.aligned_a), String.graphemes(result.aligned_b))
      |> Enum.map(fn
        {"-", _} -> " "
        {_, "-"} -> " "
        {x, x}  -> "|"
        _        -> "x"
      end)
      |> Enum.join()

    IO.puts("")
    IO.puts("  A: #{result.aligned_a}")
    IO.puts("     #{mid}")
    IO.puts("  B: #{result.aligned_b}")
    IO.puts("")
    IO.puts("  Score      : #{result.score}")
    IO.puts("  Matches    : #{result.matches}")
    IO.puts("  Mismatches : #{result.mismatches}")
    IO.puts("  Gaps       : #{result.gaps}")
    IO.puts("  Identity   : #{result.identity}%")
    IO.puts("")
  end
end


# NeedlemanWunsch.align("HEAGAWGHEE", "PAWHEAE")
