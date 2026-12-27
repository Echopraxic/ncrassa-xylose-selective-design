import sys, os
sys.path.insert(0, ".")
if __name__ == "__main__":
    import enum_cutsets
    enum_cutsets.main(out=sys.argv[1])
