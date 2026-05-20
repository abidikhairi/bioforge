defmodule Mix.Tasks.Protein.Plddt do
  alias Explorer.DataFrame
  alias BioForge.Structure.PLDDT
  use Mix.Task

  def run(argv) do
    Mix.Task.run("app.start")

    {opts, _rest, _invalid} =
      OptionParser.parse(
        argv,
        strict: [pdb_path: :string]
      )

    pdb_path =
      Keyword.get(opts, :pdb_path) || Mix.raise("Missing required option: --pdb-path")

    pdb_files =
      cond do
        File.regular?(pdb_path) and String.ends_with?(pdb_path, ".pdb") ->
          [pdb_path]

        File.dir?(pdb_path) ->
          pdb_path
          |> File.ls!()
          |> Enum.filter(&String.ends_with?(&1, ".pdb"))
          |> Enum.map(&Path.join(pdb_path, &1))

        File.regular?(pdb_path) ->
          Mix.raise("File is not a .pdb file: #{pdb_path}")

        true ->
          Mix.raise("Path does not exist: #{pdb_path}")
      end

      scores =
      pdb_files
      |> Enum.map(fn path -> {Path.basename(path), path} end)
      |> Enum.map(fn {filename, path} -> {filename, PLDDT.from_pdb(path, aggregate: true)} end)
      |> Enum.map(fn {filename, {:ok, plddt}} -> {filename, plddt} end)

    df =
      DataFrame.new(%{
        file_id: scores |> Enum.map(fn {t1, _} -> t1 end),
        plddt: scores |> Enum.map(fn {_, t2} -> t2 end)
      })

    avg_plddt = scores
      |> Enum.map(fn {_, t2} -> t2 end)
      |> then(fn vals -> Enum.sum(vals) / length(vals) end)

    IO.puts("Average PLDDT: #{avg_plddt}")

    DataFrame.to_csv(df, "/tmp/scores2.tsv", header: true, delimiter: "\t")
  end
end
