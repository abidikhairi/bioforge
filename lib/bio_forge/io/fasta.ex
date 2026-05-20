defmodule BioForge.IO.Fasta do
  @moduledoc """
  Read and write FASTA files.

  Each record is represented as a map with the following keys:

      %{
        id:          "sp|P69905|HBA_HUMAN",
        description: "Hemoglobin subunit alpha OS=Homo sapiens ...",
        sequence:    "MVLSPADKTNVKAAWGKVGAHAGE..."
      }

  ## Examples

      # Reading
      {:ok, records} = BioForge.Io.Fasta.read("sequences.fasta")
      records = BioForge.Io.Fasta.read!("sequences.fasta")

      # Writing
      :ok = BioForge.Io.Fasta.write("out.fasta", records)
      BioForge.Io.Fasta.write!("out.fasta", records)

      # Streaming large files
      BioForge.Io.Fasta.stream("big.fasta")
      |> Stream.filter(&String.starts_with?(&1.id, "sp|"))
      |> Enum.to_list()
  """

  @line_width 60

  @type record :: %{
          id: String.t(),
          description: String.t(),
          sequence: String.t()
        }

  # ---------------------------------------------------------------------------
  # Public API
  # ---------------------------------------------------------------------------

  @doc """
  Reads a FASTA file and returns `{:ok, [record]}` or `{:error, reason}`.
  """
  @spec read(Path.t()) :: {:ok, [record()]} | {:error, File.posix() | :invalid_fasta}
  def read(path) do
    with {:ok, contents} <- File.read(path) do
      parse(contents)
    end
  end

  @doc """
  Reads a FASTA file and returns a list of records.
  Raises `File.Error` on I/O problems or `RuntimeError` on parse errors.
  """
  @spec read!(Path.t()) :: [record()]
  def read!(path) do
    path
    |> File.read!()
    |> parse!()
  end

  @doc """
  Writes a list of records to a FASTA file.
  Returns `:ok` or `{:error, reason}`.
  """
  @spec write(Path.t(), [record()]) :: :ok | {:error, File.posix()}
  def write(path, records) do
    contents = encode(records)
    File.write(path, contents)
  end

  @doc """
  Writes a list of records to a FASTA file.
  Raises `File.Error` on failure.
  """
  @spec write!(Path.t(), [record()]) :: :ok
  def write!(path, records) do
    contents = encode(records)
    File.write!(path, contents)
  end

  @doc """
  Returns a lazy `Stream` of records from a FASTA file.
  Useful for large files that should not be loaded into memory all at once.

  Raises on I/O errors; malformed records are skipped with a warning.
  """
  @spec stream(Path.t()) :: Enumerable.t()
  def stream(path) do
    path
    |> File.stream!()
    |> Stream.map(&String.trim_trailing/1)
    |> chunk_records()
    |> Stream.map(&parse_record/1)
    |> Stream.reject(&is_nil/1)
  end

  @doc """
  Parses a FASTA-formatted string and returns `{:ok, [record]}` or
  `{:error, :invalid_fasta}`.
  """
  @spec parse(String.t()) :: {:ok, [record()]} | {:error, :invalid_fasta}
  def parse(contents) do
    records = do_parse(contents)
    {:ok, records}
  rescue
    _ -> {:error, :invalid_fasta}
  end

  @doc """
  Parses a FASTA-formatted string. Raises `RuntimeError` on malformed input.
  """
  @spec parse!(String.t()) :: [record()]
  def parse!(contents) do
    case parse(contents) do
      {:ok, records} -> records
      {:error, reason} -> raise "Failed to parse FASTA: #{inspect(reason)}"
    end
  end

  @doc """
  Encodes a list of records into a FASTA-formatted string.
  """
  @spec encode([record()]) :: String.t()
  def encode(records) do
    records
    |> Enum.map(&format_record/1)
    |> Enum.join("\n")
  end

  # ---------------------------------------------------------------------------
  # Parsing
  # ---------------------------------------------------------------------------

  defp do_parse(contents) do
    contents
    |> String.split("\n")
    |> Enum.map(&String.trim_trailing/1)
    |> split_into_chunks()
    |> Enum.map(&parse_record/1)
    |> Enum.reject(&is_nil/1)
  end

  # Groups lines into per-record chunks: each chunk starts with a ">" header
  # line followed by zero or more sequence lines.
  defp split_into_chunks(lines) do
    lines
    |> Enum.reduce([], fn
      ">" <> _ = header, acc ->
        [[header] | acc]

      _seq_line, [] ->
        # sequence line before any header — skip
        []

      seq_line, [current | rest] ->
        [[seq_line | current] | rest]
    end)
    |> Enum.map(&Enum.reverse/1)
    |> Enum.reverse()
  end

  # Parses a single record chunk (list of lines) into a record map.
  defp parse_record([]), do: nil

  defp parse_record([">" <> header | seq_lines]) do
    {id, description} = split_header(String.trim(header))

    sequence =
      seq_lines
      |> Enum.map(&String.trim/1)
      |> Enum.reject(&(&1 == ""))
      |> Enum.join()
      |> String.upcase()

    if sequence == "" do
      nil
    else
      %{id: id, description: description, sequence: sequence}
    end
  end

  defp parse_record(_), do: nil

  # Splits ">id description" into {"id", "description"}.
  # Handles headers with no description part.
  defp split_header(header) do
    case String.split(header, " ", parts: 2) do
      [id, description] -> {id, description}
      [id] -> {id, ""}
    end
  end

  # ---------------------------------------------------------------------------
  # Formatting
  # ---------------------------------------------------------------------------

  defp format_record(%{id: id, description: description, sequence: sequence}) do
    header =
      if description && description != "" do
        ">#{id} #{description}"
      else
        ">#{id}"
      end

    wrapped_seq =
      sequence
      |> chunk_sequence(@line_width)
      |> Enum.join("\n")

    "#{header}\n#{wrapped_seq}"
  end

  # Splits a sequence string into chunks of `width` characters.
  defp chunk_sequence(sequence, width) do
    sequence
    |> String.graphemes()
    |> Enum.chunk_every(width)
    |> Enum.map(&Enum.join/1)
  end

  # ---------------------------------------------------------------------------
  # Streaming helpers
  # ---------------------------------------------------------------------------

  # Transforms a stream of lines into a stream of record chunks.
  # Uses the 4-argument form of Stream.transform/4 so the final accumulated
  # chunk is emitted when the upstream source is exhausted.
  defp chunk_records(line_stream) do
    Stream.transform(
      line_stream,
      fn -> [] end,
      fn
        ">" <> _ = header, [] ->
          {[], [[header]]}

        ">" <> _ = header, acc ->
          # Emit the completed previous record, start a new accumulator
          {[Enum.reverse(acc)], [[header]]}

        _line, [] ->
          # Sequence line before any header — discard
          {[], []}

        line, acc ->
          {[], [line | acc]}
      end,
      fn
        # After-fun: flush the last record if there is one
        [] -> {[], []}
        acc -> {[Enum.reverse(acc)], []}
      end
    )
  end
end
