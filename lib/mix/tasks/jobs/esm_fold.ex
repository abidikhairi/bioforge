defmodule Mix.Tasks.Jobs.EsmFold do
  require Logger
  use Mix.Task

  @shortdoc ""
  def run(argv) do
    Mix.Task.run("app.start")

    {opts, _rest, _invalid} =
      OptionParser.parse(
        argv,
        strict: [fasta_file: :string, output_dir: :string]
      )

    fasta_file =
      Keyword.get(opts, :fasta_file) || Mix.raise("Missing required option: --fasta-file")

    output_dir =
      Keyword.get(opts, :output_dir) || Mix.raise("Missing required option: --output-dir")

    File.exists?(fasta_file) || Mix.raise("#{fasta_file} does not exists")

    BioForge.IO.Fasta.read!(fasta_file)
    |> Enum.filter(&(String.length(Map.get(&1, :sequence)) <= 400))
    |> Enum.map(fn record ->
      id = Map.get(record, :id)
      {id, BioForge.Api.EsmAtlas.fold_sequence(Map.get(record, :sequence))}
    end)
    |> Enum.each(fn
      {id, {:ok, pdb}} ->
        id = String.replace(id, "|", "_")
        path = Path.join(output_dir, "#{id}.pdb")

        case File.write(path, pdb) do
          :ok ->
            Logger.info("Saved: #{path}")

          {:error, reason} ->
            Logger.error("Failed to write #{path}: #{:file.format_error(reason)}")
        end

      {id, {:error, reason}} ->
        Logger.error("Folding failed for #{id}: #{inspect(reason)}")
    end)
  end
end
