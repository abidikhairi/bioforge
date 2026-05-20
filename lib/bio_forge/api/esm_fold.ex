defmodule BioForge.Api.EsmAtlas do
  @moduledoc """
  Client for the ESMAtlas protein folding API.

  Folds amino acid sequences into PDB structures using Meta's ESMFold model.

      iex> BioForge.Api.EsmAtlas.fold_sequence("KVFGRCE")
      {:ok, "HEADER ...\\nATOM ..."}

  ## Notes

  - The API has undisclosed rate limits; use `fold_many/2` for batches,
    which inserts a configurable delay between requests.
  - Sequences must be between 1 and 400 residues (API hard limit).
  - Results are raw PDB-format strings.
  - The API has had intermittent SSL issues; certificate verification
    can be disabled per-call if needed (see `:verify_ssl` option).
  """

  @base_url "https://api.esmatlas.com"
  @fold_path "/foldSequence/v1/pdb/"

  # ESMFold can be slow for long sequences — give it plenty of time.
  @default_timeout_ms 60_000
  @default_retry_count 3
  @default_retry_delay_ms 2_000

  # Polite delay between requests in batch mode to respect undisclosed rate limits.
  @default_batch_delay_ms 1_000

  @max_sequence_length 400

  @type fold_result :: {:ok, pdb :: String.t()} | {:error, fold_error()}
  @type fold_error ::
          :timeout
          | :sequence_too_long
          | :sequence_empty
          | {:http_error, status :: integer(), body :: String.t()}
          | {:network_error, reason :: term()}

  @type fold_option ::
          {:timeout, pos_integer()}
          | {:retries, non_neg_integer()}
          | {:retry_delay, pos_integer()}
          | {:verify_ssl, boolean()}

  # ---------------------------------------------------------------------------
  # Public API
  # ---------------------------------------------------------------------------

  @doc """
  Folds a single amino acid sequence via the ESMAtlas API.

  Returns `{:ok, pdb_string}` on success or `{:error, reason}` on failure.

  ## Options

    * `:timeout` — request timeout in milliseconds (default: #{@default_timeout_ms})
    * `:retries` — number of retry attempts on transient errors (default: #{@default_retry_count})
    * `:retry_delay` — delay between retries in milliseconds (default: #{@default_retry_delay_ms})
    * `:verify_ssl` — whether to verify SSL certificates (default: `true`).
      Set to `false` if the API has certificate issues.

  ## Examples

      iex> BioForge.Api.EsmAtlas.fold_sequence("KVFGRCE")
      {:ok, "HEADER ..."}

      iex> BioForge.Api.EsmAtlas.fold_sequence("KVFGRCE", timeout: 90_000, retries: 5)
      {:ok, "HEADER ..."}

      # When ESMAtlas has SSL cert issues:
      iex> BioForge.Api.EsmAtlas.fold_sequence("KVFGRCE", verify_ssl: false)
      {:ok, "HEADER ..."}
  """
  @spec fold_sequence(String.t(), [fold_option()]) :: fold_result()
  def fold_sequence(sequence, opts \\ []) do
    with :ok <- validate_sequence(sequence) do
      do_fold_with_retry(sequence, opts, retries_left(opts))
    end
  end

  @doc """
  Folds multiple sequences, returning a list of `{sequence, result}` tuples.

  Processes sequentially with a delay between requests to respect rate limits.
  Sequences that fail are tagged with `{:error, reason}` rather than raising.

  ## Options

  All options from `fold_sequence/2` plus:

    * `:batch_delay` — milliseconds to sleep between requests (default: #{@default_batch_delay_ms})
    * `:on_progress` — a 3-arity function called after each fold:
        `(index, total, result) -> any()`

  ## Example

      results = BioForge.Api.EsmAtlas.fold_many(sequences, batch_delay: 2_000)

      Enum.each(results, fn
        {seq, {:ok, pdb}} -> File.write!("output/\#{seq}.pdb", pdb)
        {seq, {:error, reason}} -> IO.warn("Failed to fold \#{seq}: \#{inspect(reason)}")
      end)
  """
  @spec fold_many([String.t()], keyword()) :: [{String.t(), fold_result()}]
  def fold_many(sequences, opts \\ []) do
    batch_delay = Keyword.get(opts, :batch_delay, @default_batch_delay_ms)
    on_progress = Keyword.get(opts, :on_progress, fn _i, _total, _result -> :ok end)
    total = length(sequences)
    fold_opts = Keyword.drop(opts, [:batch_delay, :on_progress])

    sequences
    |> Enum.with_index(1)
    |> Enum.map(fn {sequence, index} ->
      result = fold_sequence(sequence, fold_opts)
      on_progress.(index, total, result)

      # Delay after each request except the last
      if index < total, do: Process.sleep(batch_delay)

      {sequence, result}
    end)
  end

  # ---------------------------------------------------------------------------
  # Validation
  # ---------------------------------------------------------------------------

  defp validate_sequence(seq) when byte_size(seq) == 0, do: {:error, :sequence_empty}

  defp validate_sequence(seq) when byte_size(seq) > @max_sequence_length,
    do: {:error, :sequence_too_long}

  defp validate_sequence(_seq), do: :ok

  # ---------------------------------------------------------------------------
  # HTTP request + retry logic
  # ---------------------------------------------------------------------------

  defp do_fold_with_retry(sequence, opts, 0) do
    # Final attempt — no more retries after this
    do_fold(sequence, opts)
  end

  defp do_fold_with_retry(sequence, opts, retries_left) do
    case do_fold(sequence, opts) do
      {:ok, _pdb} = success ->
        success

      {:error, :timeout} = error ->
        maybe_retry(sequence, opts, retries_left, error)

      {:error, {:http_error, status, _}} = error when status >= 500 ->
        # Server-side errors are transient; retry
        maybe_retry(sequence, opts, retries_left, error)

      {:error, {:network_error, _}} = error ->
        maybe_retry(sequence, opts, retries_left, error)

      # Client errors (4xx), validation errors — don't retry
      other ->
        other
    end
  end

  defp maybe_retry(sequence, opts, retries_left, _last_error) do
    delay = Keyword.get(opts, :retry_delay, @default_retry_delay_ms)
    Process.sleep(delay)
    do_fold_with_retry(sequence, opts, retries_left - 1)
  end

  defp do_fold(sequence, opts) do
    timeout = Keyword.get(opts, :timeout, @default_timeout_ms)
    verify_ssl = Keyword.get(opts, :verify_ssl, true)

    url = @base_url <> @fold_path

    req_opts =
      [
        url: url,
        method: :post,
        body: sequence,
        headers: [{"content-type", "text/plain"}],
        receive_timeout: timeout,
        connect_options: [timeout: 10_000]
      ]
      |> maybe_disable_ssl(verify_ssl)

    case Req.request(req_opts) do
      {:ok, %Req.Response{status: 200, body: body}} ->
        {:ok, body}

      {:ok, %Req.Response{status: status, body: body}} ->
        {:error, {:http_error, status, body}}

      {:error, %Req.TransportError{reason: :timeout}} ->
        {:error, :timeout}

      {:error, reason} ->
        {:error, {:network_error, reason}}
    end
  end

  defp maybe_disable_ssl(opts, true), do: opts

  defp maybe_disable_ssl(opts, false) do
    Keyword.update(opts, :connect_options, [verify: :verify_none], fn existing ->
      Keyword.put(existing, :verify, :verify_none)
    end)
  end

  defp retries_left(opts), do: Keyword.get(opts, :retries, @default_retry_count)
end
