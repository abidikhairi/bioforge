defmodule BioForge.Structure.PLDDT do
  @moduledoc """
  Extracts per-residue pLDDT confidence scores from ESMFold/AlphaFold PDB files.

  pLDDT scores are stored in the B-factor column (cols 61-66) of ATOM records.
  Scores range from 0 to 100 — higher means more confident.

  ## Examples

      # From a file path
      {:ok, scores} = BioForge.Structure.PLDDT.from_pdb("path/to/structure.pdb")

      # From a PDB string already in memory
      {:ok, scores} = BioForge.Structure.PLDDT.from_pdb(pdb_string)

      # scores => [
      #   %{chain: "A", residue: 1, residue_name: "MET", atom: "CA", plddt: 92.3},
      #   ...
      # ]
  """

  @type score :: %{
          chain: String.t(),
          residue: integer(),
          residue_name: String.t(),
          atom: String.t(),
          plddt: float()
        }

  @doc """
  Extracts pLDDT scores from a PDB file path or a PDB-format string.

  Detects automatically whether `pdb` is a file path or raw PDB content.
  Returns `{:ok, [score]}` or `{:error, reason}`.

  When `aggregate: true`, returns a single mean pLDDT across all residues
  as `{:ok, float()}` instead of a per-residue list.
  """
  @spec from_pdb(String.t(), aggregate: boolean()) ::
          {:ok, [score()] | float()} | {:error, term()}
  def from_pdb(pdb, opts \\ []) do
    aggregate = Keyword.get(opts, :aggregate, false)

    result =
      if File.exists?(pdb) do
        from_pdb_file(pdb)
      else
        from_pdb_string(pdb)
      end

    case {result, aggregate} do
      {{:ok, scores}, true} ->
        mean =
          scores |> Enum.map(& &1.plddt) |> then(fn vals -> Enum.sum(vals) / length(vals) end)

        {:ok, mean}

      _ ->
        result
    end
  end

  # ---------------------------------------------------------------------------
  # Private
  # ---------------------------------------------------------------------------

  defp from_pdb_file(pdb_file) do
    case File.read(pdb_file) do
      {:ok, contents} -> from_pdb_string(contents)
      {:error, reason} -> {:error, {:file_read_error, reason}}
    end
  end

  defp from_pdb_string(pdb_content) when is_binary(pdb_content) do
    scores =
      pdb_content
      |> String.split("\n")
      |> Enum.filter(&atom_record?/1)
      |> Enum.map(&parse_atom_line/1)
      |> Enum.reject(&is_nil/1)
      # One pLDDT per residue is enough — keep only CA atoms
      |> Enum.filter(&(&1.atom == "CA"))

    if scores == [] do
      {:error, :no_atom_records_found}
    else
      {:ok, scores}
    end
  end

  # PDB ATOM line fixed-column layout (1-indexed, as per PDB spec):
  #  1- 6   Record type  "ATOM  "
  #  7-11   Atom serial number
  # 13-16   Atom name
  # 17      Alternate location indicator
  # 18-20   Residue name
  # 22      Chain ID
  # 23-26   Residue sequence number
  # 31-38   X orthogonal coordinate
  # 39-46   Y orthogonal coordinate
  # 47-54   Z orthogonal coordinate
  # 55-60   Occupancy
  # 61-66   B-factor (pLDDT in ESMFold/AlphaFold output)
  defp parse_atom_line(line) do
    with true <- byte_size(line) >= 66,
         atom_name <- line |> binary_part(12, 4) |> String.trim(),
         residue_name <- line |> binary_part(17, 3) |> String.trim(),
         chain <- line |> binary_part(21, 1) |> String.trim(),
         residue_str <- line |> binary_part(22, 4) |> String.trim(),
         bfactor_str <- line |> binary_part(60, 6) |> String.trim(),
         {residue, ""} <- Integer.parse(residue_str),
         {plddt, ""} <- Float.parse(bfactor_str) do
      %{
        chain: chain,
        residue: residue,
        residue_name: residue_name,
        atom: atom_name,
        plddt: plddt
      }
    else
      _ -> nil
    end
  end

  defp atom_record?("ATOM  " <> _), do: true
  defp atom_record?(_), do: false
end
