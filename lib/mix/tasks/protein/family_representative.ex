defmodule Mix.Tasks.Protein.FamilyRepresentative do
  use Mix.Task

  alias BioForge.SequenceSimilarity.NeedlmanWunsch
  alias Explorer.DataFrame

  require Explorer.DataFrame

  @shortdoc "Walk the protein families and extract a representative per family"
  def run(argv) do
    {opts, _rest, _invalid} =
      OptionParser.parse(
        argv,
        strict: [family_seq_dir: :string]
      )

    output_file = "./data/family_rep.txt"

    families_dir =
      Keyword.get(opts, :family_seq_dir) || Mix.raise("Missing required option: --family-seq-dir")

    File.dir?(families_dir) || Mix.raise("#{families_dir} is not a directory")

    processed_families =
      File.stream!(output_file)
      |> Enum.map(fn line -> String.trim(line) end)
      |> Enum.filter(&(not String.equivalent?("", &1)))
      |> Enum.map(&String.split(&1, "\t"))
      |> MapSet.new(fn [_entry, _identity, path] -> path end)

    {:ok, file} = File.open(output_file, [:append, :utf8])

    num_entries = 10
    ProgressBar.render(0, num_entries)

    File.ls!(families_dir)
    |> Enum.map(&Path.join(families_dir, &1))
    |> Enum.reject(&MapSet.member?(processed_families, &1))
    |> Enum.take(num_entries)
    |> Enum.with_index(1)
    |> Task.async_stream(
      fn {family_path, i} ->
        result = process_family_dir(family_path)
        ProgressBar.render(i, num_entries)
        result
      end,
      max_concurrency: 2,
      timeout: :infinity
    )
    |> Enum.each(fn {:ok, map} ->
      line =
        "#{Map.get(map, "entry_a")}\t#{Map.get(map, "avg_identity")}\t#{Map.get(map, "family_dir")}"

      IO.puts(file, line)
      :file.sync(file)
    end)

    :file.close(file)
  end

  defp process_family_dir(family_dir) do
    df =
      Path.join(family_dir, "*.csv")
      |> Path.wildcard()
      |> Enum.map(&DataFrame.from_csv!(&1, header: false))
      |> DataFrame.concat_rows()
      |> DataFrame.rename(["EntryA", "SequenceA"])

    num_seq = min(DataFrame.n_rows(df), 100)

    df = df |> DataFrame.sample(num_seq)

    seq_a =
      df
      |> DataFrame.to_rows()

    seq_b =
      df
      |> DataFrame.rename(["EntryB", "SequenceB"])
      |> DataFrame.to_rows()

    seq_product =
      for i <- seq_a,
          j <- seq_b,
          i["EntryA"] != j["EntryB"],
          do: %{
            "entryA" => i["EntryA"],
            "sequenceA" => i["SequenceA"],
            "entryB" => j["EntryB"],
            "sequenceB" => j["SequenceB"]
          }

    map_entry_fn = fn entry ->
      {entry["entryA"], entry["entryB"],
       NeedlmanWunsch.align(entry["sequenceA"], entry["sequenceB"])}
    end

    align_res =
      seq_product
      |> Task.async_stream(
        fn entry ->
          {a, b, align} = map_entry_fn.(entry)
          {a, b, Map.get(align, :identity)}
        end,
        max_concurrency: 4,
        timeout: :infinity
      )
      |> Enum.map(fn {:ok, result} -> result end)

    res_map =
      DataFrame.new(%{
        entry_a: align_res |> Enum.map(fn {a, _, _} -> a end),
        entry_b: align_res |> Enum.map(fn {_, b, _} -> b end),
        identity: align_res |> Enum.map(fn {_, _, identity} -> identity end)
      })
      |> DataFrame.group_by("entry_a")
      |> DataFrame.summarise(avg_identity: mean(identity))
      |> DataFrame.sort_by(desc: avg_identity)
      |> DataFrame.to_rows()
      |> Enum.to_list()
      |> List.first()

    Map.put(res_map, "family_dir", family_dir)
  end
end
