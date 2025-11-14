import sys
import os

def create_ss_index(ss_filename):
    entries = []
    with open(ss_filename, 'rb') as f:
        offset = 0
        while True:
            start_offset = offset
            entry_data = bytearray()
            while True:
                byte = f.read(1)
                if not byte:
                    break
                offset += 1
                if byte == b'\0':
                    break
                entry_data += byte
            if not entry_data and not byte:
                break
            if len(entry_data) == 0:
                continue
            try:
                entry_str = entry_data.decode('utf-8', errors='ignore')
                if '\t' in entry_str:
                    key_str, data = entry_str.split('\t', 1)
                    key = int(key_str)
                else:
                    print(f"Warning: No tab found at offset {start_offset}, using auto key")
                    key = len(entries)
                    data = entry_str
            except Exception as e:
                print(f"Warning: Parse error at offset {start_offset}: {e}")
                key = len(entries)
            length = offset - start_offset
            entries.append({
                'key': key,
                'offset': start_offset,
                'length': length
            })
    return entries

def write_index_text(index_filename, entries):
    entries_sorted = sorted(entries, key=lambda x: x['key'])
    with open(index_filename, 'w') as f:
        for entry in entries_sorted:
            f.write(f"{entry['key']}\t{entry['offset']}\t{entry['length']}\n")
    print(f"✓ Created index: {index_filename}")
    print(f"  Total entries: {len(entries)}")

def verify_index(ss_filename, entries, num_verify=5):
    print("\n=== Verifying Index ===")
    with open(ss_filename, 'rb') as f:
        for i, entry in enumerate(entries[:num_verify]):
            f.seek(entry['offset'])
            data = f.read(entry['length'])
            data_clean = data.rstrip(b'\0')
            try:
                data_str = data_clean.decode('utf-8', errors='ignore')
                if '\t' in data_str:
                    key_str, sequence = data_str.split('\t', 1)
                else:
                    key_str = "?"
                    sequence = data_str
                if len(sequence) > 80:
                    seq_display = sequence[:80] + '...'
                else:
                    seq_display = sequence
                print(f"Entry {i} (key={entry['key']}):")
                print(f"  Offset: {entry['offset']}")
                print(f"  Length: {entry['length']}")
                print(f"  Parsed key: {key_str}")
                print(f"  Sequence length: {len(sequence)} aa")
                print(f"  Sequence: {seq_display}")
                print()
            except Exception as e:
                print(f"Entry {i}: Parse error - {e}")
                print()

def get_statistics(ss_filename, entries):
    if not entries:
        return
    print("\n=== Statistics ===")
    print(f"Total entries: {len(entries)}")
    lengths = []
    empty_count = 0
    with open(ss_filename, 'rb') as f:
        for entry in entries:
            f.seek(entry['offset'])
            data = f.read(entry['length']).rstrip(b'\0')
            data_str = data.decode('utf-8', errors='ignore')
            if '\t' in data_str:
                _, sequence = data_str.split('\t', 1)
            else:
                sequence = data_str
            if sequence == '@@':
                empty_count += 1
            else:
                lengths.append(len(sequence))
    print(f"Valid sequences: {len(lengths)}")
    print(f"Empty entries (@@): {empty_count}")
    if lengths:
        print(f"\nSequence length statistics:")
        print(f"  Min: {min(lengths)} aa")
        print(f"  Max: {max(lengths)} aa")
        print(f"  Avg: {sum(lengths) / len(lengths):.1f} aa")

def validate_reference(index_filename, expected="0\t0\t329"):
    print("\n=== Validation ===")
    with open(index_filename, 'r') as f:
        first_line = f.readline().strip()
    print(f"Expected: {expected}")
    print(f"Generated: {first_line}")
    if first_line == expected:
        print("✓ PERFECT MATCH!")
        return True
    else:
        print("✗ Mismatch")
        return False

def main():
    if len(sys.argv) < 2:
        print("Usage: python create_ss_index.py <ss_file> [output_index]")
        print()
        print("Example:")
        print("  python create_ss_index.py d12asa_db_ss")
        sys.exit(1)
    ss_filename = sys.argv[1]
    if not os.path.exists(ss_filename):
        print(f"Error: File not found: {ss_filename}")
        sys.exit(1)
    if len(sys.argv) >= 3:
        index_filename = sys.argv[2]
    else:
        index_filename = ss_filename + '.index'
    print("=" * 70)
    print("FoldSeek _ss Index Creator (Following C++ DBWriter Logic)")
    print("=" * 70)
    print(f"Input:  {os.path.abspath(ss_filename)}")
    print(f"Output: {os.path.abspath(index_filename)}")
    print(f"Size:   {os.path.getsize(ss_filename):,} bytes")
    print("=" * 70)
    print()
    print("Parsing _ss file (format: key\\tdata\\0)...")
    entries = create_ss_index(ss_filename)
    if not entries:
        print("Error: No entries found")
        sys.exit(1)
    write_index_text(index_filename, entries)
    verify_index(ss_filename, entries)
    get_statistics(ss_filename, entries)
    validate_reference(index_filename, "0\t0\t329")
    print("\n" + "=" * 70)
    print(f"✓ Index saved to: {os.path.abspath(index_filename)}")
    print("=" * 70)

if __name__ == '__main__':
    main()
